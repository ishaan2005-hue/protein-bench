#!/usr/bin/env python3
"""Local dev server for Protein Bench: serves the static app and a /api/dock
endpoint that runs real AutoDock Vina docking (receptor/ligand prep via Open
Babel). Run with the protein-dock conda environment:

    conda run -n protein-dock python server.py
"""
import concurrent.futures
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

try:
    from vina import Vina
except ImportError:
    sys.exit("The 'vina' package isn't installed in this Python environment.\n"
              "Run with: conda run -n protein-dock python server.py")

PORT = 8744
DIR = os.path.dirname(os.path.abspath(__file__))
OBABEL = os.path.join(os.path.dirname(sys.executable), "obabel")
if not os.path.isfile(OBABEL):
    sys.exit("Can't find 'obabel' next to this Python interpreter (%s).\n"
              "Run with: conda run -n protein-dock python server.py" % sys.executable)
PADDING = 10.0       # angstrom padding around the known ligand's extent
MIN_BOX = 20.0        # minimum search box size per axis

# Scoring a ligand against Vina maps that don't cover one of its atom types (e.g. halogens
# like iodine) isn't a catchable Python exception -- it's a fatal abort in Vina's C++ core
# that kills the whole process. Run that one risky step in its own subprocess so a crash
# there can only fail that step, never take the whole docking server down with it.
_NATIVE_SCORE_SCRIPT = """
import sys, json
from vina import Vina
receptor, ligand = sys.argv[1], sys.argv[2]
cx, cy, cz, sx, sy, sz = [float(x) for x in sys.argv[3:9]]
v = Vina(sf_name="vina", verbosity=0)
v.set_receptor(receptor)
v.set_ligand_from_file(ligand)
v.compute_vina_maps(center=[cx, cy, cz], box_size=[sx, sy, sz])
energies = v.score()
print(json.dumps({"affinity": float(energies[0])}))
"""


def score_native_ligand(receptor_pdbqt, native_pdbqt, center, size, tmp):
    script_path = os.path.join(tmp, "_score_native.py")
    with open(script_path, "w") as f:
        f.write(_NATIVE_SCORE_SCRIPT)
    try:
        result = subprocess.run(
            [sys.executable, script_path, receptor_pdbqt, native_pdbqt] +
            [str(v) for v in (list(center) + list(size))],
            capture_output=True, text=True, timeout=60
        )
        if result.returncode != 0:
            return None
        data = json.loads(result.stdout.strip().splitlines()[-1])
        return round(data["affinity"], 2)
    except Exception:
        return None


def fetch_url_text(url, timeout=30):
    with urllib.request.urlopen(url, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def fetch_json(url, timeout=30):
    return json.loads(fetch_url_text(url, timeout=timeout))


def lookup_literature_potency(ligand_code):
    """Best-effort: real literature binding data (ChEMBL) for a PDB ligand, so a Vina docking run
    can be sanity-checked against a known potency for ANY structure's native ligand, not just a
    couple of hand-picked examples. Resolves the ligand by exact InChIKey match (no name/SMILES
    fuzziness), so it only ever returns data for a ligand ChEMBL actually has, never a guess.
    Returns None (never raises) if the ligand isn't in PDB's component dictionary, has no InChIKey,
    or isn't in ChEMBL, or if either public API is unreachable -- this must never break docking."""
    try:
        # Short timeouts: this is a best-effort extra on top of a docking run that can already take
        # 30-90s, and a slow/unreachable external host must never add a comparable delay on top --
        # a connection left idle that long risks looking like a dropped/failed request to the client.
        comp = fetch_json("https://data.rcsb.org/rest/v1/core/chemcomp/" + urllib.parse.quote(ligand_code.upper()),
                           timeout=6)
        inchi_key = None
        for d in comp.get("pdbx_chem_comp_descriptor", []):
            if d.get("type") == "InChIKey":
                inchi_key = d.get("descriptor")
                break
        if not inchi_key:
            return None

        mol_url = "https://www.ebi.ac.uk/chembl/api/data/molecule.json?" + urllib.parse.urlencode(
            {"molecule_structures__standard_inchi_key": inchi_key})
        molecules = fetch_json(mol_url, timeout=6).get("molecules", [])
        if not molecules:
            return None
        mol = molecules[0]
        chembl_id = mol["molecule_chembl_id"]

        act_url = "https://www.ebi.ac.uk/chembl/api/data/activity.json?" + urllib.parse.urlencode({
            "molecule_chembl_id": chembl_id, "pchembl_value__isnull": "false",
            "order_by": "-pchembl_value", "limit": 3,
        })
        activities = fetch_json(act_url, timeout=6).get("activities", [])

        return {
            "chemblId": chembl_id,
            "prefName": mol.get("pref_name"),
            "maxPhase": mol.get("max_phase"),
            "activities": [{
                "target": a.get("target_pref_name"),
                "organism": a.get("target_organism"),
                "type": a.get("standard_type"),
                "value": a.get("standard_value"),
                "units": a.get("standard_units"),
                "pchembl": a.get("pchembl_value"),
                "year": a.get("document_year"),
            } for a in activities],
        }
    except Exception:
        return None


def parse_mmcif_atoms(cif_text):
    """Minimal parser for the mmCIF _atom_site loop (no external deps). Needed because
    many newer/larger structures (e.g. big cryo-EM GPCR complexes) aren't available in
    legacy PDB format at all, so we can't always just download a .pdb file."""
    lines = cif_text.splitlines()
    field_names = []
    data_start = None
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith("_atom_site."):
            field_names.append(s.split(".", 1)[1].split()[0])
        elif field_names and data_start is None:
            data_start = i
            break
    if data_start is None:
        raise ValueError("couldn't find an _atom_site loop in this mmCIF file")

    idx = {name: pos for pos, name in enumerate(field_names)}
    required = ["group_PDB", "type_symbol", "label_atom_id", "auth_comp_id",
                "Cartn_x", "Cartn_y", "Cartn_z", "auth_asym_id", "auth_seq_id", "pdbx_PDB_model_num"]
    missing = [n for n in required if n not in idx]
    if missing:
        raise ValueError("mmCIF _atom_site loop is missing field(s): " + ", ".join(missing))

    atoms = []
    first_model = None
    for line in lines[data_start:]:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if s.startswith("_") or s.startswith("loop_") or s.startswith("data_"):
            break
        parts = s.split()
        if len(parts) < len(field_names):
            continue
        model = parts[idx["pdbx_PDB_model_num"]]
        if first_model is None:
            first_model = model
        if model != first_model:
            continue  # only the first model (handles NMR-style multi-model entries)
        atoms.append({
            "record": parts[idx["group_PDB"]],
            "element": parts[idx["type_symbol"]],
            "atom_name": parts[idx["label_atom_id"]].strip('"'),
            "resname": parts[idx["auth_comp_id"]],
            "chain": parts[idx["auth_asym_id"]],
            "resseq": parts[idx["auth_seq_id"]],
            "x": float(parts[idx["Cartn_x"]]),
            "y": float(parts[idx["Cartn_y"]]),
            "z": float(parts[idx["Cartn_z"]]),
        })
    return atoms


def atoms_to_pdb_text(atoms):
    """Write mmCIF-parsed atoms as fixed-column legacy PDB ATOM/HETATM records, matching
    the column positions split_receptor_and_pocket()/parse_atom_line() expect."""
    lines = []
    for i, a in enumerate(atoms):
        serial = (i + 1) % 100000
        name = a["atom_name"][:4]
        name = name.ljust(4) if len(name) < 4 else name
        try:
            resseq = int(float(a["resseq"])) % 10000
        except ValueError:
            resseq = 0
        line = (
            "%-6s%5d %4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s" % (
                a["record"], serial, name, a["resname"][:3], (a["chain"] or " ")[:1],
                resseq, a["x"], a["y"], a["z"], 1.0, 0.0, a["element"][:2]
            )
        )
        lines.append(line)
    return "\n".join(lines) + "\n"


def parse_legacy_pdb_atoms(pdb_text):
    """Parse legacy PDB ATOM/HETATM records into the same atom-dict shape parse_mmcif_atoms
    produces, so both sources converge to one representation downstream."""
    atoms = []
    for line in pdb_text.splitlines():
        rec = line[0:6].strip() if len(line) >= 6 else ""
        if rec not in ("ATOM", "HETATM") or len(line) < 54:
            continue
        atoms.append({
            "record": rec,
            "element": (line[76:78].strip() if len(line) >= 78 else "") or line[12:14].strip()[:1],
            "atom_name": line[12:16].strip(),
            "resname": line[17:20].strip(),
            "chain": line[21:22].strip(),
            "resseq": line[22:26].strip(),
            "x": float(line[30:38]),
            "y": float(line[38:46]),
            "z": float(line[46:54]),
        })
    return atoms


def fetch_structure_atoms(pdb_id):
    """Fetch a structure's atoms, trying legacy PDB first and falling back to mmCIF.
    mmCIF is needed for entries RCSB doesn't ship as legacy PDB at all -- notably ones
    with 4-5 character ligand codes (the newer extended PDB chemical component ids),
    which can't fit in legacy PDB's 3-column residue name field in the first place."""
    try:
        pdb_text = fetch_url_text("https://files.rcsb.org/download/" + pdb_id.upper() + ".pdb")
        return parse_legacy_pdb_atoms(pdb_text)
    except urllib.error.HTTPError:
        cif_text = fetch_url_text("https://files.rcsb.org/download/" + pdb_id.upper() + ".cif")
        return parse_mmcif_atoms(cif_text)


def split_receptor_and_pocket(atoms, ligand_code):
    protein_atoms = [a for a in atoms if a["record"] == "ATOM"]
    ligand_atoms = [a for a in atoms if a["record"] == "HETATM" and a["resname"] == ligand_code]
    return protein_atoms, ligand_atoms


def compute_box(ligand_atoms):
    xs = [a["x"] for a in ligand_atoms]
    ys = [a["y"] for a in ligand_atoms]
    zs = [a["z"] for a in ligand_atoms]
    center = [(min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2, (min(zs) + max(zs)) / 2]
    size = [
        max(MIN_BOX, (max(xs) - min(xs)) + 2 * PADDING),
        max(MIN_BOX, (max(ys) - min(ys)) + 2 * PADDING),
        max(MIN_BOX, (max(zs) - min(zs)) + 2 * PADDING),
    ]
    return center, size


def run(cmd):
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(" ".join(cmd) + "\n" + result.stderr[-2000:])
    return result.stdout


def dock(pdb_id, ligand_code, ligand_sdf, exhaustiveness=8, n_poses=5):
    atoms = fetch_structure_atoms(pdb_id)
    protein_atoms, ligand_atoms = split_receptor_and_pocket(atoms, ligand_code)
    if not protein_atoms:
        raise ValueError("No protein (ATOM) records found in " + pdb_id)
    if not ligand_atoms:
        raise ValueError("Couldn't find bound ligand '" + ligand_code + "' in " + pdb_id +
                          " to center the search box on")
    center, size = compute_box(ligand_atoms)

    with tempfile.TemporaryDirectory() as tmp:
        receptor_pdb = os.path.join(tmp, "receptor.pdb")
        receptor_pdbqt = os.path.join(tmp, "receptor.pdbqt")
        ligand_sdf_path = os.path.join(tmp, "ligand.sdf")
        ligand_pdbqt = os.path.join(tmp, "ligand.pdbqt")
        out_pdbqt = os.path.join(tmp, "out.pdbqt")

        with open(receptor_pdb, "w") as f:
            f.write(atoms_to_pdb_text(protein_atoms) + "END\n")
        with open(ligand_sdf_path, "w") as f:
            f.write(ligand_sdf)

        run([OBABEL, receptor_pdb, "-O", receptor_pdbqt, "-xr"])
        run([OBABEL, ligand_sdf_path, "-O", ligand_pdbqt, "--partialcharge", "gasteiger"])

        v = Vina(sf_name="vina", verbosity=0)
        v.set_receptor(receptor_pdbqt)
        v.set_ligand_from_file(ligand_pdbqt)
        v.compute_vina_maps(center=center, box_size=size)
        v.dock(exhaustiveness=exhaustiveness, n_poses=n_poses)
        v.write_poses(out_pdbqt, n_poses=n_poses, overwrite=True)
        energies = v.energies(n_poses=n_poses)

        best_pdb_path = os.path.join(tmp, "best.pdb")
        run([OBABEL, out_pdbqt, "-O", best_pdb_path, "-f", "1", "-l", "1"])
        with open(best_pdb_path) as f:
            best_pose_pdb = f.read()

        # A single combined structure (receptor + our docked pose, in one coordinate space, native
        # ligand excluded since protein_atoms never included it) -- needed so the client can ask
        # Mol* for real spatial "residues near this pose" and H-bonds, which only works when both
        # belong to the same loaded structure. Give the pose a predictable chain/resname so the
        # client can select it reliably regardless of whatever obabel assigned.
        pose_atoms = parse_legacy_pdb_atoms(best_pose_pdb)
        for a in pose_atoms:
            a["chain"] = "Z"
            a["resname"] = "LIG"
            a["resseq"] = "1"
        complex_pdb = atoms_to_pdb_text(protein_atoms) + atoms_to_pdb_text(pose_atoms) + "END\n"

        # Best-effort reference point: score the structure's own co-crystallized ligand, in its
        # original bound pose, with this same scoring function -- gives a like-for-like number to
        # compare the designed molecule's docking score against (not a literature affinity). Maps
        # are recomputed for this ligand's own atom types (e.g. halogens the designed molecule may
        # not have) in an isolated subprocess -- see score_native_ligand().
        native_affinity = None
        try:
            native_pdb = os.path.join(tmp, "native_ligand.pdb")
            native_pdbqt = os.path.join(tmp, "native_ligand.pdbqt")
            with open(native_pdb, "w") as f:
                f.write(atoms_to_pdb_text(ligand_atoms) + "END\n")
            run([OBABEL, native_pdb, "-O", native_pdbqt, "--partialcharge", "gasteiger"])
            native_affinity = score_native_ligand(receptor_pdbqt, native_pdbqt, center, size, tmp)
        except Exception:
            native_affinity = None  # ligand too exotic for obabel's bond perception -- just omit it

    # Real literature potency for this structure's native ligand (ChEMBL, via a free public API
    # call -- no key, no paid service), so the Vina score above has a genuine known-affinity point
    # of reference for ANY structure, not just a couple of hand-picked examples. Best-effort: most
    # ligands in most structures won't be in ChEMBL at all, and that's a normal, expected outcome.
    # Hard overall deadline on top of the per-call timeouts inside it, in case DNS resolution or
    # something else doesn't honor those -- this must never meaningfully delay the dock response.
    lit_pool = concurrent.futures.ThreadPoolExecutor(max_workers=1)
    try:
        native_literature = lit_pool.submit(lookup_literature_potency, ligand_code).result(timeout=20)
    except Exception:
        native_literature = None  # includes concurrent.futures.TimeoutError -- give up, don't wait
    finally:
        lit_pool.shutdown(wait=False)  # don't block the response on a thread we've already given up on

    poses = []
    for i, row in enumerate(energies):
        poses.append({
            "rank": i + 1,
            "affinity": round(float(row[0]), 2),
            "rmsdLb": round(float(row[1]), 2) if len(row) > 1 else None,
            "rmsdUb": round(float(row[2]), 2) if len(row) > 2 else None,
        })

    return {
        "bestPosePdb": best_pose_pdb,
        "complexPdb": complex_pdb,
        "poses": poses,
        "box": {"center": center, "size": size},
        "nativeLigandAffinity": native_affinity,
        "nativeLigandLiterature": native_literature,
    }


class Handler(BaseHTTPRequestHandler):
    def _set_json(self, code=200):
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Access-Control-Allow-Origin", "*")
        self.end_headers()

    def do_OPTIONS(self):
        self.send_response(204)
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Methods", "POST, GET, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.end_headers()

    def do_POST(self):
        if self.path != "/api/dock":
            self._set_json(404)
            self.wfile.write(json.dumps({"error": "not found"}).encode())
            return
        try:
            length = int(self.headers.get("Content-Length", 0))
            body = json.loads(self.rfile.read(length))
            pdb_id = body["pdbId"]
            ligand_code = body["ligandCode"]
            ligand_sdf = body["ligandSdf"]
            exhaustiveness = int(body.get("exhaustiveness", 8))
            t0 = time.time()
            result = dock(pdb_id, ligand_code, ligand_sdf, exhaustiveness=exhaustiveness)
            result["elapsedSeconds"] = round(time.time() - t0, 1)
            self._set_json(200)
            self.wfile.write(json.dumps(result).encode())
        except Exception as e:
            self._set_json(500)
            self.wfile.write(json.dumps({"error": str(e)}).encode())

    def do_GET(self):
        # Serve static files from this directory (same behavior as `python3 -m http.server`)
        path = self.path.split("?")[0]
        if path == "/":
            path = "/index.html"
        full = os.path.normpath(os.path.join(DIR, path.lstrip("/")))
        if not full.startswith(DIR) or not os.path.isfile(full):
            self.send_response(404)
            self.end_headers()
            return
        ctype = "text/html; charset=utf-8" if full.endswith(".html") else (
            "text/css; charset=utf-8" if full.endswith(".css") else (
            "application/javascript; charset=utf-8" if full.endswith(".js") else "application/octet-stream"))
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Access-Control-Allow-Origin", "*")
        self.end_headers()
        with open(full, "rb") as f:
            self.wfile.write(f.read())

    def log_message(self, fmt, *args):
        print("[%s] %s" % (self.log_date_time_string(), fmt % args))


if __name__ == "__main__":
    server = ThreadingHTTPServer(("", PORT), Handler)
    print("Protein Bench + docking server on http://localhost:%d" % PORT)
    server.serve_forever()

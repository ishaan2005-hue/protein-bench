#!/usr/bin/env python3
"""Local dev server for Protein Bench: serves the static app and a /api/dock
endpoint that runs real AutoDock Vina docking (receptor/ligand prep via Open
Babel). Run with the protein-dock conda environment:

    conda run --no-capture-output -n protein-dock python server.py

(--no-capture-output matters: without it, conda buffers this process's
stdout/stderr entirely, so nothing below ever reaches the log file.)
"""
import concurrent.futures
import json
import os
import socket
import subprocess
import sys
import tempfile
import time
import traceback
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
    which can't fit in legacy PDB's 3-column residue name field in the first place.
    Falls back on ANY fetch/parse problem with the legacy file (not just a 404), and
    also falls back when the legacy file parsed to zero atoms -- both cases are real,
    observed failure modes, not just the "entry isn't shipped as legacy PDB" case."""
    try:
        pdb_text = fetch_url_text("https://files.rcsb.org/download/" + pdb_id.upper() + ".pdb")
        atoms = parse_legacy_pdb_atoms(pdb_text)
        if atoms:
            return atoms
    except (urllib.error.URLError, socket.timeout, ValueError):
        pass
    cif_text = fetch_url_text("https://files.rcsb.org/download/" + pdb_id.upper() + ".cif")
    return parse_mmcif_atoms(cif_text)


def pick_ligand_instance(copies, protein_atoms, preferred_chain=None):
    """Choose ONE bound copy of the ligand to define the pocket.

    Most structures carry the same ligand several times -- once per chain in the asymmetric
    unit, plus the occasional one parked on the surface. Taking every copy as a single "ligand",
    as this did before, put the search box around all of them at once: on 6WGT, three copies of
    LSD across the asymmetric unit gave an 87,000 A^3 box spanning three separate sites, five
    times Vina's own recommended ceiling. A box that size wrecks the result twice over -- the
    same exhaustiveness is spread across five times the volume, so poses get worse, and the pose
    can settle into a different copy's site than the one on screen. It also fed three
    disconnected molecules to Open Babel as if they were one, which is why the native-ligand
    reference score came back empty on exactly these entries.

    Preference order: the chain the caller is looking at, then whichever copy is most enclosed by
    protein, since a ligand with neighbours on all sides is in the real pocket and one with few is
    a surface or crystal-packing artifact. Atom count breaks a tie, so a complete copy beats a
    partly disordered one.
    """
    if not copies:
        return []
    if preferred_chain:
        wanted = [c for c in copies if c[0]["chain"] == preferred_chain]
        if wanted:
            copies = wanted
    if len(copies) == 1:
        return copies[0]

    def burial(copy):
        xs = [a["x"] for a in copy]; ys = [a["y"] for a in copy]; zs = [a["z"] for a in copy]
        lo = (min(xs) - 4.5, min(ys) - 4.5, min(zs) - 4.5)
        hi = (max(xs) + 4.5, max(ys) + 4.5, max(zs) + 4.5)
        # Bounding-box prefilter first: without it this is every ligand atom against every one of
        # a few thousand protein atoms, for every copy, on a request that is already slow enough.
        near = [p for p in protein_atoms
                if lo[0] <= p["x"] <= hi[0] and lo[1] <= p["y"] <= hi[1] and lo[2] <= p["z"] <= hi[2]]
        count = 0
        for p in near:
            for a in copy:
                dx = p["x"] - a["x"]; dy = p["y"] - a["y"]; dz = p["z"] - a["z"]
                if dx * dx + dy * dy + dz * dz <= 20.25:  # 4.5 A
                    count += 1
                    break
        return count

    return max(copies, key=lambda c: (burial(c), len(c)))


def split_receptor_and_pocket(atoms, ligand_code, ligand_chain=None):
    protein_atoms = [a for a in atoms if a["record"] == "ATOM"]
    matching = [a for a in atoms if a["record"] == "HETATM" and a["resname"] == ligand_code]
    grouped = {}
    order = []
    for a in matching:
        key = (a["chain"], a["resseq"])
        if key not in grouped:
            grouped[key] = []
            order.append(key)
        grouped[key].append(a)
    copies = [grouped[k] for k in order]
    return protein_atoms, pick_ligand_instance(copies, protein_atoms, ligand_chain)


MAX_BOX = 70.0  # angstrom -- Vina's map allocation is cubic in edge length, so an unusually
                # long native ligand (a peptide, a nucleotide) must not blow this up unbounded


def compute_box(ligand_atoms):
    xs = [a["x"] for a in ligand_atoms]
    ys = [a["y"] for a in ligand_atoms]
    zs = [a["z"] for a in ligand_atoms]
    center = [(min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2, (min(zs) + max(zs)) / 2]
    size = [
        min(MAX_BOX, max(MIN_BOX, (max(xs) - min(xs)) + 2 * PADDING)),
        min(MAX_BOX, max(MIN_BOX, (max(ys) - min(ys)) + 2 * PADDING)),
        min(MAX_BOX, max(MIN_BOX, (max(zs) - min(zs)) + 2 * PADDING)),
    ]
    return center, size


def run(cmd, timeout=120):
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        raise RuntimeError(" ".join(cmd) + "\ntimed out after %ss" % timeout)
    if result.returncode != 0:
        raise RuntimeError(" ".join(cmd) + "\n" + result.stderr[-2000:])
    return result.stdout


def dock(pdb_id, ligand_code, ligand_sdf, exhaustiveness=8, n_poses=5, on_progress=None,
         ligand_chain=None):
    # on_progress, when given, is called with a short human-readable string at each natural stage
    # boundary below -- purely cosmetic (a live docking console instead of one static "this can take
    # 30-90 seconds" message), so it must never affect control flow: default to a no-op rather than
    # littering every call site below with an `if on_progress` check.
    if on_progress is None:
        on_progress = lambda message: None

    on_progress("Fetching " + pdb_id + " from RCSB...")
    atoms = fetch_structure_atoms(pdb_id)
    on_progress("Splitting receptor from the " + ligand_code + " pocket, computing search box...")
    protein_atoms, ligand_atoms = split_receptor_and_pocket(atoms, ligand_code, ligand_chain)
    if not protein_atoms:
        raise ValueError("No protein (ATOM) records found in " + pdb_id)
    if not ligand_atoms:
        raise ValueError("Couldn't find bound ligand '" + ligand_code + "' in " + pdb_id +
                          " to center the search box on")
    center, size = compute_box(ligand_atoms)
    on_progress("Search box: %.0f x %.0f x %.0f A on the %s copy in chain %s." % (
        size[0], size[1], size[2], ligand_code, ligand_atoms[0]["chain"] or "?"))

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

        # -p 7.4 is not cosmetic, it decides the answer. Vina's hydrogen-bond term reads AutoDock
        # atom types, and those types are derived from which heavy atoms carry a polar hydrogen:
        # an N with an attached H is a donor, an N without one is an acceptor. A crystal or cryo-EM
        # structure ships no hydrogens at all, so preparing the receptor without -p left every
        # serine, threonine, tyrosine, lysine, arginine and backbone amide in the pocket typed as
        # acceptor-only -- the protein could accept a hydrogen bond but never donate one. On a
        # 5-HT2A receptor that meant 0 donor hydrogens across 7000 atoms.
        #
        # The ligand has the mirror-image problem. PubChem serves the neutral free base, so a basic
        # amine arrives uncharged and gets typed NA (acceptor). At pH 7.4 that amine is protonated
        # and is the ligand's strongest DONOR -- for every aminergic drug it is the anchor that
        # pairs with the conserved aspartate at the bottom of the pocket. Docking the neutral form
        # deletes that anchor, and Vina, with nothing holding the amine down, is free to turn the
        # molecule over and satisfy some other donor instead.
        #
        # Open Babel's Gasteiger charges come out wrong for the protonated species (it has no
        # parameters for a charged nitrogen, so the net charge drifts off the formal value). That
        # is harmless here and deliberately left alone: the Vina scoring function is gauss, repulsion,
        # hydrophobic and hydrogen-bonding only -- it has no electrostatic term and never reads the
        # charge column. Only AutoDock4's scoring function would, and this server does not use it.
        on_progress("Preparing receptor with Open Babel (hydrogens at pH 7.4, partial charges)...")
        run([OBABEL, receptor_pdb, "-O", receptor_pdbqt, "-xr", "-p", "7.4"])
        on_progress("Preparing ligand with Open Babel (protonating at pH 7.4)...")
        run([OBABEL, ligand_sdf_path, "-O", ligand_pdbqt, "-p", "7.4", "--partialcharge", "gasteiger"])
        # obabel often exits 0 having converted nothing -- catch that here, as a clear error,
        # rather than letting it surface later as an opaque Vina failure on an empty receptor/ligand.
        if not os.path.getsize(receptor_pdbqt):
            raise RuntimeError("obabel produced an empty receptor -- " + pdb_id + " may not have parsed cleanly")
        if not os.path.getsize(ligand_pdbqt):
            raise RuntimeError("obabel couldn't convert this ligand (empty output) -- its structure may be too unusual")

        v = Vina(sf_name="vina", verbosity=0)
        v.set_receptor(receptor_pdbqt)
        v.set_ligand_from_file(ligand_pdbqt)
        on_progress("Computing AutoDock Vina docking grid (%.0f×%.0f×%.0f Å search box)..." % tuple(size))
        v.compute_vina_maps(center=center, box_size=size)
        on_progress("Running AutoDock Vina (exhaustiveness=%d) -- this is the slow part..." % exhaustiveness)
        v.dock(exhaustiveness=exhaustiveness, n_poses=n_poses)
        on_progress("Vina finished -- writing and parsing poses...")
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
        # Pick a chain letter for the pose that no receptor chain already uses -- legacy PDB chain
        # IDs are truncated to one character (see atoms_to_pdb_text), so on an entry whose real
        # (possibly multi-character, e.g. mmCIF-sourced) chain IDs truncate to "Z" the hardcoded
        # choice used here before would collide and merge the pose into that receptor chain.
        used_chains = set(a["chain"][:1] for a in protein_atoms if a["chain"])
        pose_chain = next((c for c in "ZYXWVUTSRQ" if c not in used_chains), "9")
        pose_atoms = parse_legacy_pdb_atoms(best_pose_pdb)
        for a in pose_atoms:
            a["chain"] = pose_chain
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
            on_progress("Scoring the native co-crystallized ligand for comparison...")
            native_pdb = os.path.join(tmp, "native_ligand.pdb")
            native_pdbqt = os.path.join(tmp, "native_ligand.pdbqt")
            with open(native_pdb, "w") as f:
                f.write(atoms_to_pdb_text(ligand_atoms) + "END\n")
            # Same pH-7.4 preparation as the docked ligand above -- this number is only meaningful
            # as a like-for-like reference, so both molecules have to be typed the same way.
            run([OBABEL, native_pdb, "-O", native_pdbqt, "-p", "7.4", "--partialcharge", "gasteiger"])
            native_affinity = score_native_ligand(receptor_pdbqt, native_pdbqt, center, size, tmp)
        except Exception:
            native_affinity = None  # ligand too exotic for obabel's bond perception -- just omit it

    # Real literature potency for this structure's native ligand (ChEMBL, via a free public API
    # call -- no key, no paid service), so the Vina score above has a genuine known-affinity point
    # of reference for ANY structure, not just a couple of hand-picked examples. Best-effort: most
    # ligands in most structures won't be in ChEMBL at all, and that's a normal, expected outcome.
    # Hard overall deadline on top of the per-call timeouts inside it, in case DNS resolution or
    # something else doesn't honor those -- this must never meaningfully delay the dock response.
    on_progress("Looking up literature potency for " + ligand_code + " (ChEMBL)...")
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
        "poseChain": pose_chain,
        "poses": poses,
        "box": {"center": center, "size": size},
        "nativeLigandAffinity": native_affinity,
        "nativeLigandLiterature": native_literature,
    }


OLLAMA_URL = "http://127.0.0.1:11434/api/generate"
OLLAMA_MODEL = "llama3.2:3b"

# The command templates the deterministic chat router (runCommand, in app_template.html) already
# understands. The LLM's only job is to rewrite free-form/creative phrasing into the CLOSEST one of
# these, preserving every specific (name, chain letter, residue number) EXACTLY as the user gave it
# -- it never invents one. That keeps all real parsing/execution in the existing, already-tested
# regex router: the model is a normalizer in front of it, not a replacement for it. If a message
# already matches one of these, or doesn't clearly match any of them, it's passed through unchanged.
NORMALIZER_SYSTEM_PROMPT = """You rewrite a user's free-form request to a protein-visualization tool \
into ONE of the following canonical command forms, so a simple keyword-matching router can handle it. \
Preserve every specific detail (protein/ligand name, chain letter, residue number) EXACTLY as the user \
wrote it -- never invent, guess, or correct one that wasn't given. If the message already closely \
matches one of these forms, or doesn't clearly match any of them, output it UNCHANGED.

Canonical forms:
- load <protein name or PDB ID>
- dock <ligand name> in <target name>
- show the binding pocket
- spin
- stop
- cartoon / surface / ball and stick / spacefill
- color by chain
- show water / hide water
- show ligand / hide ligand
- reset view
- highlight residue <number> chain <letter>  (chain part optional)
- highlight chain <letter>
- open the designer
- a direct factual question about the loaded structure (resolution, organism, method, chains, \
ligands, etc.) -- leave these mostly as-is

Examples (follow these mappings exactly for similar phrasing -- they disambiguate the pairs that \
matter most: rotating vs. stopping, and the different render styles):
"make it spin" -> spin
"can you rotate this for me" -> spin
"turn the structure around" -> spin
"pause the rotation" -> stop
"freeze it" -> stop
"make it look like a surface" -> surface
"show it as a solid blob" -> surface
"show the backbone as ribbons" -> cartoon
"show individual atoms as balls and sticks" -> ball and stick
"show every atom as a sphere" -> spacefill
"I want to see every chain in a different color" -> color by chain
"what drug is bound here" -> what ligand is bound
"get rid of the water molecules" -> hide water

Output ONLY the rewritten command text on a single line. No explanation, no quotes, no punctuation \
around it, nothing else."""


def ollama_normalize(text, context, timeout=6):
    """Best-effort: ask a small local Ollama model to rewrite creative/ambiguous phrasing into one of
    the chat router's known command forms (see NORMALIZER_SYSTEM_PROMPT). Returns None on ANY failure
    (Ollama not installed/running, model not pulled, timeout, bad response) so the caller falls back
    to routing the user's original text itself -- this must never be a hard dependency."""
    ctx_lines = []
    if context.get("pdbId"):
        ctx_lines.append("Currently loaded: %s (%s)" % (context["pdbId"], context.get("title") or "untitled"))
        if context.get("chains"):
            ctx_lines.append("Chains: " + ", ".join(context["chains"]))
        if context.get("ligands"):
            ctx_lines.append("Bound ligands: " + ", ".join(context["ligands"]))
    else:
        ctx_lines.append("No structure is currently loaded.")
    prompt = NORMALIZER_SYSTEM_PROMPT + "\n\n" + "\n".join(ctx_lines) + "\n\nUser message: " + text

    body = json.dumps({
        "model": OLLAMA_MODEL,
        "prompt": prompt,
        "stream": False,
        "options": {"num_predict": 60, "temperature": 0},
    }).encode()
    req = urllib.request.Request(OLLAMA_URL, data=body, headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8", errors="replace"))
    except Exception:
        # Ollama not installed/running, model not pulled, timed out, or returned something unparsable --
        # all of these just mean "no normalization available this time", never a hard error up to the
        # client, since this feature must stay fully optional.
        return None
    out = (data.get("response") or "").strip().strip('"').strip()
    # Guard rails against the model going off-script: a real normalization is short and single-line --
    # anything longer or multi-line is treated as a failure (caller falls back to the raw text) rather
    # than risking a garbled or explanatory response being routed as if it were a command.
    if not out or "\n" in out or len(out) > 200:
        return None
    return out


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
        if self.path == "/api/dock":
            return self._do_dock()
        if self.path == "/api/llm-route":
            return self._do_llm_route()
        self._set_json(404)
        self.wfile.write(json.dumps({"error": "not found"}).encode())

    def _do_dock(self):
        # Request validation still happens synchronously, exactly as before: nothing has been sent
        # yet at this point, so a bad request can still get a normal 400/500 status + a single plain
        # JSON error body.
        try:
            length = int(self.headers.get("Content-Length", 0))
            body = json.loads(self.rfile.read(length))
            missing = [k for k in ("pdbId", "ligandCode", "ligandSdf") if k not in body]
            if missing:
                raise ValueError("missing required field(s): " + ", ".join(missing))
            pdb_id = body["pdbId"]
            ligand_code = body["ligandCode"]
            ligand_sdf = body["ligandSdf"]
            # Clamped, not just int()-parsed: an unbounded client-supplied exhaustiveness can pin
            # every core indefinitely (there's no timeout around v.dock() itself -- Vina's own C++
            # loop isn't interruptible from Python once started).
            exhaustiveness = max(1, min(32, int(body.get("exhaustiveness", 8))))
            # Optional: which copy of the ligand the client has on screen. Omitted, the server
            # picks the best-enclosed one itself -- see pick_ligand_instance.
            ligand_chain = (body.get("ligandChain") or "").strip()[:4] or None
        except Exception as e:
            code = 400 if isinstance(e, (KeyError, ValueError)) else 500
            self._set_json(code)
            self.wfile.write(json.dumps({"error": str(e)}).encode())
            return

        # From here the response body is newline-delimited JSON, written incrementally as dock()
        # moves through its stages, so the client can show live progress instead of going silent for
        # the full 30-90s Vina call: zero or more {"type":"progress",...} lines, then exactly one
        # {"type":"done"|"error",...} line with the real result. No Content-Length or chunked framing
        # needed -- like every other response in this file, the client reads until this connection
        # closes, and a browser's fetch() body reader already surfaces bytes as they arrive on that
        # same connection-close-delimited stream.
        #
        # Once these headers go out the HTTP status is committed to 200, so a failure partway through
        # dock() can no longer become a 4xx/5xx -- it's reported as a "type":"error" line instead.
        self.send_response(200)
        self.send_header("Content-Type", "application/x-ndjson")
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Cache-Control", "no-cache")
        self.end_headers()

        client_gone = []  # mutable flag a nested function can set; a plain bool can't be rebound from inside one

        def send_line(obj):
            if client_gone:
                return
            try:
                self.wfile.write((json.dumps(obj) + "\n").encode())
                self.wfile.flush()
            except OSError:
                client_gone.append(True)  # tab closed mid-dock -- stop writing, let dock() finish quietly

        try:
            t0 = time.time()
            payload = dock(pdb_id, ligand_code, ligand_sdf, exhaustiveness=exhaustiveness,
                            ligand_chain=ligand_chain,
                            on_progress=lambda message: send_line({"type": "progress", "message": message}))
            payload["elapsedSeconds"] = round(time.time() - t0, 1)
            send_line({"type": "done", "payload": payload})
        except Exception as e:
            print("[dock error] %s: %s" % (type(e).__name__, e))
            traceback.print_exc()
            send_line({"type": "error", "message": str(e)})

    def _do_llm_route(self):
        code = 200
        payload = None
        try:
            length = int(self.headers.get("Content-Length", 0))
            body = json.loads(self.rfile.read(length))
            text = body.get("text", "")
            if not text or not text.strip():
                raise ValueError("missing required field: text")
            normalized = ollama_normalize(text, body.get("context") or {})
            payload = {"normalized": normalized}  # null when Ollama is unavailable or the result was rejected
        except Exception as e:
            code = 400 if isinstance(e, ValueError) else 500
            payload = {"error": str(e), "normalized": None}
        self._set_json(code)
        self.wfile.write(json.dumps(payload).encode())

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

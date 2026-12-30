# Protein Bench

A local, free, medicinal-chemistry-focused protein viewer and molecule-docking bench. Search and load any PDB structure, sketch or look up a small molecule, and dock it into the binding pocket with real AutoDock Vina — from one line of plain text, with no paid API and no cloud dependency.

It opens on a real protein, already loaded. There is no splash, no sign-in and no tour: the structure fills the window, the controls are unlabelled marks along the edges, and pressing `?` names every one of them at once.

**[Try the hosted demo](https://ishaan2005-hue.github.io/protein-bench/)** (no install — docking and the LLM fallback need the local backend below, everything else works)

![Protein Bench, open on a structure](docs/screenshots/loaded-structure.jpg)

## What it does

- **Load any protein structure** from the PDB by name, gene, or ID ("acetylcholinesterase", "HIV protease", `1EVE`), or drag in your own `.pdb`/`.cif` file.
- **Ask it things in plain language** — "show the binding pocket", "highlight residue 453 chain A", "color by chain", "spin" — routed through a deterministic command parser, with a local LLM (via [Ollama](https://ollama.com)) as a fallback for phrasing the parser doesn't recognize.
- **See the pocket the way a paper draws it.** Focusing a ligand puts a translucent shell over everything within 5 Å, names the residues on small cards, colours the drug so it cannot be confused with its surroundings, and draws each hydrogen bond as a dashed line labelled with its length — magenta where the ligand donates, green where it accepts.
- **Sketch a molecule** in a built-in 2D editor ([OpenChemLib](https://github.com/cheminfo/openchemlib-js)), or pull one up by name (local examples + a live PubChem lookup), and get instant drug-likeness / ADMET-style red flags.
- **Dock it for real.** The designed molecule is converted and docked into the loaded structure's binding pocket with [AutoDock Vina](https://vina.scripps.edu/), scored against the structure's own native ligand (and, where available, real ChEMBL literature potency) as a sanity check.
- **Screen a batch of candidates** against one target in a single pass, ranked by predicted binding affinity — the actual workflow a real virtual-screening pass looks like, not just one molecule at a time.

| Binding pocket, with H-bond distances | Molecule designer | Batch screening |
|---|---|---|
| ![The K97 pocket of 4TVG, residues named and hydrogen bonds measured](docs/screenshots/docked-pose.jpg) | ![Aspirin sketched, with properties and ChEMBL comparison](docs/screenshots/designer.jpg) | ![Three candidates ranked by predicted affinity](docs/screenshots/batch-screening.jpg) |

## Why

Most "AI drug discovery" demos either fake the chemistry or require a paid API key before you can even look at a protein. This one runs entirely on your own machine: the structure/chemistry data comes from free public APIs (RCSB, PDBe, PubChem, ChEMBL), the docking is real physics-based scoring (not an LLM guessing), and the natural-language layer is a small local model, not a subscription.

## Architecture

```
┌─────────────────────────────┐        ┌────────────────────────────────────┐
│  Browser (index.html)       │        │  server.py (stdlib http.server)     │
│  Mol* viewer + one ask line │        │                                     │
│                              │        │  POST /api/dock                    │
│  Deterministic command      │──JSON──▶  obabel → AutoDock Vina → poses     │
│  router (regex) ─┐          │        │                                     │
│                   │ fallback │        │  POST /api/llm-route                │
│                   ▼         │──JSON──▶  proxies to local Ollama            │
│  normalizeWithLLM() ────────┘        │  (free-text → canonical command)    │
└─────────────────────────────┘        └────────────────────────────────────┘
         │                                          │
         ▼                                          ▼
  RCSB / PDBe / PubChem / ChEMBL           Ollama (llama3.2:3b, local)
  (structure + chemistry data,                (best-effort NL fallback,
   called directly from the client)            never a hard dependency)
```

The app is a single static page (`index.html`, generated from `app_template.html` — edit the template, never the output) plus one small Python server that does exactly two things a browser can't: run the `obabel`/Vina subprocess pipeline, and proxy requests to a local LLM. Everything else — search, structure facts, residue/chain commands, the molecule designer — talks directly to free public REST APIs from client-side JS.

**The ask line isn't an LLM.** It's a regex-based intent router with ~15 recognized command shapes (load, dock, highlight, spin, style, facts, etc.). Only when nothing matches does it ask a local model to rewrite the phrasing into one of those shapes and try again — so the app works identically with or without Ollama installed, and a slow/unavailable model can never block a command that was already recognized.

## Running it

Requires [conda](https://docs.conda.io) (for `vina` + `openbabel`) and, optionally, [Ollama](https://ollama.com) for the natural-language fallback.

```bash
conda env create -f environment.yml
conda activate protein-dock
conda run --no-capture-output -n protein-dock python server.py
```

Then open http://localhost:8744. For the local-LLM fallback, separately run:

```bash
ollama pull llama3.2:3b
ollama serve
```

Everything works without Ollama running — the ask line just falls back to "Not sure what that means" for phrasing its regex router doesn't recognize, instead of asking the model to rephrase it first.

## Hosted demo (no install)

`docs/index.html` is a static copy of the same app, served via GitHub Pages — no backend, so search/load/commands/facts/the molecule designer all work exactly as above (they call RCSB/PDBe/PubChem/ChEMBL directly from the browser), but docking and the LLM-command fallback are unavailable — asking to dock something tells you so directly instead of failing silently, rather than pretending to run Vina with nothing behind it. Run it locally for the real thing.

## Keys

Every control has a key, and `?` holds all their names on screen at once.

| | |
|---|---|
| `P` `S` `C` `B` `F` | pocket, surface, ribbon, sticks, spheres |
| `H` `W` `R` | colour by chain, water, spin |
| `space` | fit in view |
| `D` `O` `T` | draw a molecule, open a file, light/dark |
| `⌘K` | find a command |
| `?` | name everything |
| `Esc` | back out, one layer at a time |

Typing anything else goes straight to the ask line.

## Tech stack

- [Mol*](https://molstar.org) / `pdbe-molstar` for 3D structure rendering
- [OpenChemLib](https://github.com/cheminfo/openchemlib-js) for the 2D molecule sketcher and property calculations
- [AutoDock Vina](https://vina.scripps.edu/) (Python bindings) + [Open Babel](http://openbabel.org/) for real docking
- Python stdlib `http.server` — no framework, no database
- [Ollama](https://ollama.com) (`llama3.2:3b`) for the optional local natural-language fallback
- Public data: [RCSB PDB](https://www.rcsb.org/), [PDBe](https://www.ebi.ac.uk/pdbe/), [PubChem](https://pubchem.ncbi.nlm.nih.gov/), [ChEMBL](https://www.ebi.ac.uk/chembl/)

# Protein Bench

A local, free, medicinal-chemistry-focused protein viewer and molecule-docking bench. Search and load any PDB structure, sketch or look up a small molecule, and dock it into the binding pocket with real AutoDock Vina — all from a chat bar, with no paid API and no cloud dependency.

**[Try the hosted demo](https://ishaan2005-hue.github.io/protein-bench/)** (no install — docking and the LLM fallback need the local backend below, everything else works)

![Protein Bench demo](docs/demo.gif)

## What it does

- **Load any protein structure** from the PDB by name, gene, or ID ("acetylcholinesterase", "HIV protease", `1EVE`), or drag in your own `.pdb`/`.cif` file.
- **Ask it things in plain language** — "show the binding pocket", "highlight residue 453 chain A", "color by chain", "spin" — routed through a deterministic command parser, with a local LLM (via [Ollama](https://ollama.com)) as a fallback for phrasing the parser doesn't recognize.
- **Sketch a molecule** in a built-in 2D editor ([OpenChemLib](https://github.com/cheminfo/openchemlib-js)), or pull one up by name (local examples + a live PubChem lookup), and get instant drug-likeness / ADMET-style red flags.
- **Dock it for real.** The designed molecule is converted and docked into the loaded structure's binding pocket with [AutoDock Vina](https://vina.scripps.edu/), scored against the structure's own native ligand (and, where available, real ChEMBL literature potency) as a sanity check.
- **Screen a batch of candidates** against one target in a single pass, ranked by predicted binding affinity — the actual workflow a real virtual-screening pass looks like, not just one molecule at a time.

| Loaded structure | Docked pose vs. literature | Batch screening results |
|---|---|---|
| ![Loaded 1EVE with facts panel](docs/screenshots/loaded-structure.jpg) | ![Docked aspirin scored against real ChEMBL potency](docs/screenshots/docked-pose.jpg) | ![Ranked batch screening results](docs/screenshots/batch-screening.jpg) |

## Why

Most "AI drug discovery" demos either fake the chemistry or require a paid API key before you can even look at a protein. This one runs entirely on your own machine: the structure/chemistry data comes from free public APIs (RCSB, PDBe, PubChem, ChEMBL), the docking is real physics-based scoring (not an LLM guessing), and the natural-language layer is a small local model, not a subscription.

## Architecture

```
┌─────────────────────────────┐        ┌────────────────────────────────────┐
│  Browser (index.html)       │        │  server.py (stdlib http.server)     │
│  Mol* viewer + chat UI      │        │                                     │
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

The app is a single static page (`index.html`, built from `app_template.html`) plus one small Python server that does exactly two things a browser can't: run the `obabel`/Vina subprocess pipeline, and proxy requests to a local LLM. Everything else — search, structure facts, residue/chain commands, the molecule designer — talks directly to free public REST APIs from client-side JS.

**The chat bar isn't an LLM.** It's a regex-based intent router with ~15 recognized command shapes (load, dock, highlight, spin, style, facts, etc.). Only when nothing matches does it ask a local model to rewrite the phrasing into one of those shapes and try again — so the app works identically with or without Ollama installed, and a slow/unavailable model can never block a command that was already recognized.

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

Everything works without Ollama running — the chat bar just falls back to "I'm not sure what you mean" for phrasing its regex router doesn't recognize, instead of asking the model to rephrase it first.

## Hosted demo (no install)

`docs/index.html` is a static copy of the same app, served via GitHub Pages — no backend, so search/load/chat/facts/the molecule designer all work exactly as above (they call RCSB/PDBe/PubChem/ChEMBL directly from the browser), but docking and the LLM-command fallback are unavailable — asking to dock something tells you so directly instead of failing silently, rather than pretending to run Vina with nothing behind it. Run it locally for the real thing.

## Tech stack

- [Mol*](https://molstar.org) / `pdbe-molstar` for 3D structure rendering
- [OpenChemLib](https://github.com/cheminfo/openchemlib-js) for the 2D molecule sketcher and property calculations
- [AutoDock Vina](https://vina.scripps.edu/) (Python bindings) + [Open Babel](http://openbabel.org/) for real docking
- Python stdlib `http.server` — no framework, no database
- [Ollama](https://ollama.com) (`llama3.2:3b`) for the optional local natural-language fallback
- Public data: [RCSB PDB](https://www.rcsb.org/), [PDBe](https://www.ebi.ac.uk/pdbe/), [PubChem](https://pubchem.ncbi.nlm.nih.gov/), [ChEMBL](https://www.ebi.ac.uk/chembl/)

# Khukuri v3.0 - Quick Start Guide

<p align="center">
  <img src="assets/logo.png" width="300" alt="Khukuri Virtual Lab Logo">
</p>

Khukuri is a research-grade, autonomous drug-discovery platform designed for Antimicrobial Resistance (AMR). It integrates multi-agent orchestration, physics-based docking, and the PINCER counter-evolution engine.

---

## 🚀 What's New in v3.0 (The PINCER Update)

Khukuri now features the **PINCER Counter-Evolution Engine**, a Darwin-Gödel co-evolutionary system for preempting antimicrobial resistance:

- **Darwin-Gödel Engine**: Fully autonomous in-silico drug discovery pipeline that optimizes against predicted future mutations.
- **Minimax Pharmacological Duel**: Models resistance as a zero-sum game ($s^* = \arg\max \min K$), ensuring drugs are effective against the worst-case bacterial threats.
- **2-Bit DNA Hardware Logic**: Optimized binary encoding for Markov-biased mutation prediction and $O(1)$ complementation.
- **Mutation Space Mapping (Vertical)**: Pre-computes the finite cluster of viable chromosomal mutations (the "Red Team A").
- **HGT Network Mapping (Horizontal)**: Predicts the acquisition of resistance genes (e.g., *vanA*, *mecA*) via plasmids and mobile elements from the microbiome (the "Red Team B").
- **Skeleton Key Objective**: Evolving molecules that maintain binding affinity across an entire cluster of predicted mutants.

---

## 📦 Installation

```bash
# Clone the repository
git clone https://github.com/your-repo/khukuri.git
cd khukuri

# Install dependencies
pip install -r requirements.txt
```

---

## 🔍 Quick Test (30 seconds)

Verify your entire installation (Core, ADMET, Docking, PINCER, Synthesis, and Agents) using the automated smoke test:

```bash
python scripts/quick_test.py
```

Expected output:
```
[OK] Core modules
[OK] ADMET modules
[OK] Target discovery modules
[OK] Molecule design modules
[OK] Docking modules
[OK] Resistance modules (including PINCER)
...
[SUCCESS] All tests passed! Khukuri is ready to use.
```

---

## 🛠️ Core Modules & Usage

### 1. PINCER Counter-Evolution (New)
Pre-empt resistance by evolving "Skeleton Key" molecules that target the entire viable mutation space of a pocket.

```python
from src.resistance import PincerEngine

# Initialize the engine
pincer = PincerEngine(population_size=100, n_generations=50)

# Phase 1: Map the viable threat landscape (Red Team)
threats = pincer.map_threats("AMILVCFYWHDEKRSTGNPQ", list(range(20)))

# Phase 2: Evolve the Skeleton Key drug (Blue Team)
seed_drugs = ["c1ccccc1", "c1ccncc1", "c1ccoc1"]
apex = pincer.evolve(seed_drugs)
print(f"Apex Skeleton Key: {apex.smiles} (Minimax Score: {apex.minimax_score:.4f})")
```

### 2. Autonomous AMR Discovery (The Macro Loop)
The primary entry point for drug discovery. This workflow automates target selection, compound generation, multi-agent analysis and PINCER resistance prediction.

```python
from src.workflows import run_amr_discovery

# Discover compounds for M. tuberculosis
results = run_amr_discovery(
    pathogen='Mycobacterium tuberculosis',
    priority='critical',
    n_compounds=20,
    n_iterations=3
)

print(f"Targets identified: {len(results['targets'])}")
print(f"Iterations completed: {len(results['iterations'])}")
print(f"Resistance profile: {results['resistance_profile']}")
for rec in results['recommendations']:
    print(f"Recommendation: {rec['type']} -> {rec['compound_id']}")
```

### 3. Molecular Docking & Binding Site Detection
Physics-based validation of drug candidates against bacterial targets using AutoDock Vina. Requires the `vina` and `obabel` binaries on your PATH.

```python
from rdkit import Chem
from rdkit.Chem import AllChem
from src.docking import BindingSiteDetector, ReceptorPrep, VinaWrapper

# 1. Download and clean a receptor structure
prep = ReceptorPrep()
pdb_file = prep.download_pdb('<pdb_id>', output_dir='data/pdb')
receptor_pdb = prep.clean_receptor(pdb_file, output_file='data/pdb/receptor_clean.pdb')

# 2. Detect the binding-site center from the structure
detector = BindingSiteDetector(receptor_pdb)
center = detector.auto_detect()                       # (x, y, z)
pocket_residues = detector.get_pocket_residues(center, radius=10.0)

# 3. Dock a ligand against a receptor in PDBQT format
#    (convert the cleaned PDB once, e.g.: obabel receptor_clean.pdb -O receptor.pdbqt -xr)
vina = VinaWrapper(
    receptor_pdbqt='data/pdb/receptor.pdbqt',
    binding_site=center,
    box_size=(24, 24, 24),
    exhaustiveness=8,
)

ligand = Chem.AddHs(Chem.MolFromSmiles('c1ccncc1'))
AllChem.EmbedMolecule(ligand, randomSeed=42)   # docking needs a 3D conformer
result = vina.dock_molecule(ligand, output_prefix='data/docking/ligand')
print(f"Binding affinity: {result['score']} kcal/mol (poses: {result['output_file']})")
```

### 4. ADMET & Molecular Design
AI-driven molecule generation, fragment-based design, and property optimization.

```python
from src.molecule_design import MoleculeGenerator
from src.admet import predict_admet

# Generate candidates (returns a list of canonical SMILES)
generator = MoleculeGenerator()
candidates = generator.generate_molecules(n_molecules=100)

# Filter by pharmacokinetics
for smiles in candidates:
    props = predict_admet(smiles)
    if props['bioavailability'] > 0.6:
        print(f"High-oral-bioavailability candidate: {smiles}")
```

### 5. World Model & Knowledge Graph
Persistent state tracking (Kosmos Engine) and Bayesian learning loop.

```python
from src.world_model import WorldStateTracker, KnowledgeGraph

world = WorldStateTracker()
kg = KnowledgeGraph()

# Add discovery observations
kg.add_binding('COMP_001', 'InhA', affinity=-8.5)
world.update_compound('COMP_001', {'smiles': 'CCO', 'activity': 'active'})
world.add_hypothesis('Compound binds InhA', ['docking'], 0.85)
```

### 6. Resistance Analysis (Genomics & Microbiology)
Analyze clinical resistance mutations and track MIC (Minimum Inhibitory Concentration) data.

```python
from src.bioknowledge import ResistanceDatabase
from src.genomics import ResistanceGenomicsAnalyzer
from src.microbiology import MICAnalyzer

# Query resistance genes
db = ResistanceDatabase()
genes = db.get_genes_by_organism('S. aureus')

# Analyze mutations (e.g. rpoB S531L)
analyzer = ResistanceGenomicsAnalyzer()
profile = analyzer.analyze_mutation_profile('rpoB', ['S531L'])

# Track MIC data
mic = MICAnalyzer()
mic.add_mic_result('COMP_001', 'ATCC_25923', 'rifampicin', 0.5)
```

---

## 🧪 Run Examples & Tests

### Examples
| Example | Description |
| :--- | :--- |
| `python examples/amr_discovery_example.py` | Full end-to-end AMR discovery workflow |
| `python examples/pincer_example.py` | Standalone demonstration of the PINCER engine |
| `python examples/world_model_example.py` | Knowledge graph and state tracking |

### Tests
```bash
# Run the full test suite (Core, ADMET, Genomics, etc.)
python -m pytest tests/ -v

# Run the specific PINCER counter-evolution tests
make test-pincer
```

---

## ⚙️ Configuration

Customize the discovery pipeline by editing `config/amr_config.yaml`:

```yaml
# PINCER Engine Parameters
pincer:
  population_size: 100
  n_generations: 50
  transition_weight: 0.7  # Markov transition bias
  fitness_threshold: 0.3  # Biological hard ceiling for viable mutants

# Discovery Workflow Parameters
amr_discovery:
  default_pathogen: "Mycobacterium tuberculosis"
  n_compounds_per_iteration: 20
  n_iterations: 3
```

---

## 🏗️ Architecture

```
Khukuri Virtual Lab
├── workflows/         # End-to-end pipelines (AMR Discovery)
├── resistance/        # PINCER Engine, Darwin-Godel Loop
├── docking/           # Vina Wrapper, Pocket Detection
├── molecule_design/   # Generation & Optimization
├── world_model/       # Kosmos Engine, Knowledge Graph
├── bioknowledge/      # Pathogen & Resistance Databases
└── agents/            # Multi-agent Orchestration
```

---

## 📜 Version & Status

**Version**: 3.0.0 (PINCER Counter-Evolution Update)
**Status**: Research-grade — in active development, not validated for regulatory submissions or clinical use
**Author**: Khukuri Research Team

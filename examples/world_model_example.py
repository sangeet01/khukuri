"""
World model & knowledge graph example.

Demonstrates the live session state (WorldStateTracker), the shared
KnowledgeGraph, and cross-session persistence via WorldModelManager.

Run from the repo root:
    python examples/world_model_example.py
"""

import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.world_model import WorldStateTracker, KnowledgeGraph, WorldModelManager

# ---------------------------------------------------------------------------
# 1. Live session state — tracks compounds, targets and hypotheses
# ---------------------------------------------------------------------------
world = WorldStateTracker()

world.update_compound('COMP_001', {'smiles': 'CCO', 'activity': 'active'})
world.update_target('InhA', {'druggability': 0.9})
world.add_hypothesis(
    'COMP_001 binds InhA competitively',
    ['docking', 'mic_assay'],   # evidence required to validate
    0.85,                       # initial confidence
)

# ---------------------------------------------------------------------------
# 2. Knowledge graph — shared entities and their relationships
# ---------------------------------------------------------------------------
kg = KnowledgeGraph()

kg.add_target('InhA', {'druggability': 0.9, 'organism': 'M. tuberculosis'})
kg.add_compound('COMP_001', {'smiles': 'CCO', 'mw': 46.07})
kg.add_binding('COMP_001', 'InhA', affinity=-8.5)

print('Graph nodes:', sorted(kg.graph.nodes()))
print('Multi-target compounds:',
      kg.find_multi_target_compounds(min_targets=2))

# ---------------------------------------------------------------------------
# 3. Persistent world model — knowledge survives across sessions
#    (stores under a per-project directory, restored on next start_run)
# ---------------------------------------------------------------------------
wm = WorldModelManager(project='world_model_example')

wm.start_run(
    pathogen='Mycobacterium tuberculosis',
    context={'note': 'examples/world_model_example.py'},
)
wm.record_strain('Mycobacterium tuberculosis',
                 resistance_profile={'resistant_to': ['isoniazid']})
wm.record_target('InhA', druggability=0.9, essentiality=0.8,
                 organism='Mycobacterium tuberculosis')
wm.record_compound('COMP_001', smiles='CCO',
                   docking_score=-8.5)
summary = wm.end_run(results={'status': 'example complete'})

print('\nWorld model summary:')
for key, value in summary.items():
    print(f'  {key}: {value}')

print('\nLive state summary:', world.get_state_summary())
print('\nActive hypotheses:', world.get_active_hypotheses())

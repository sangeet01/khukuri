"""Simulate resistance evolution and run PINCER counter-evolution"""

import logging
import numpy as np
from .hgt_mapper import make_pincer_with_hgt
from .threat_fitness import ThreatAwareFitnessFunction

logger = logging.getLogger('khukuri')


class EvolutionSimulator:
    """Simulate resistance evolution and run PINCER counter-evolution"""
    
    def __init__(self, population_size=100, n_generations=50):
        # Use the HGT-aware Pincer engine
        self.pincer = make_pincer_with_hgt(
            population_size=population_size, 
            n_generations=n_generations
        )
        self.fitness_fn = ThreatAwareFitnessFunction()
    
    def simulate(self, target_combo, generations=100, mutation_rate=1e-7,
                 genome_length=None):
        """Standard resistance evolution simulation.

        Args:
            target_combo: dict with a 'targets' key listing target proteins
            generations: number of bacterial generations to simulate
            mutation_rate: per-base-per-generation mutation rate used for
                Drake's-rule scaling. The historical default (1e-7) models a
                strong mutator phenotype; E. coli wild type is ~1e-10/bp.
            genome_length: optional genome size override. Defaults to the
                E. coli K-12 reference size (4.6 Mb) used by the PINCER
                MarkovMutationMatrix.
        """
        num_targets = len(target_combo.get('targets', [1]))

        # Drake's rule (Drake 1991): genomic mutation rate = per-bp rate x
        # genome length, roughly constant across DNA-based microbes
        # (~0.003 mutations/genome/generation for E. coli). Canonical
        # parameters live in MarkovMutationMatrix (pincer_engine).
        if genome_length is None:
            genome_length = self.pincer.markov.genome_length
        mutations_per_generation = mutation_rate * genome_length
        
        # Single target: resistance emerges early
        single_gen = int(generations * 0.3)
        
        # Multi-target: resistance emerges much later
        multi_gen = int(generations * (0.3 + 0.6 * (num_targets - 1) / 3))
        
        return {
            'single_target': {
                'resistance_generation': single_gen,
                'resistance_frequency': 0.8
            },
            'multi_target': {
                'resistance_generation': multi_gen,
                'resistance_frequency': 0.1
            },
            'delay_factor': multi_gen / single_gen if single_gen > 0 else 1,
            'mutations_per_generation': mutations_per_generation
        }

    def run_pincer(self, wild_type_seq, active_site_indices, seed_smiles, 
                   known_mutations=None, knowledge_graph=None, 
                   target_strain="S. aureus"):
        """
        Run the PINCER counter-evolution engine with Dual Red Teams.
        
        1. Red Team A: Map viable mutation space (Vertical)
        2. Red Team B: Map HGT threats (Horizontal)
        3. Blue Team: Evolve Skeleton Key drug via minimax
        """
        logger.info("Starting PINCER Counter-Evolution run (Dual Red Team)")
        
        # Phase 1a: Red Team (Vertical)
        self.pincer.map_threats(
            wild_type_seq, active_site_indices, known_mutations
        )
        
        # Phase 1b: Red Team (Horizontal)
        if knowledge_graph:
            self.pincer.map_hgt_threats(
                knowledge_graph, 
                target_strain=target_strain
            )
        
        # Phase 2: Blue Team
        apex = self.pincer.evolve(seed_smiles, fitness_fn=self.fitness_fn)
        
        results = self.pincer.get_results()

        # Add threat breakdown to results
        results['threat_breakdown'] = self.pincer.get_threat_breakdown()

        # Threat analysis: structural breakdown of the mapped resistance
        # landscape (viable mutants by mutation count + dead zones).
        threats = self.pincer.viable_threats
        results['threat_analysis'] = {
            'total_viable': len(threats),
            'dead_zones': len(self.pincer.mapper.dead_zones),
            'single_mutants': sum(
                1 for t in threats if len(t.mutations) == 1
            ),
            'double_mutants': sum(
                1 for t in threats if len(t.mutations) == 2
            ),
        }
        
        logger.info(
            f"PINCER run complete. Apex minimax score: {results['apex_drug']['minimax_score']:.4f} "
            f"against {results['threat_breakdown']['total']} total threats"
        )
        
        return results

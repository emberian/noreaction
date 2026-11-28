"""Formal propositional consistency, minimal-unsatisfiable-core, and dependency closure audit
for Orion's Arm's Canon Axioms (`oa_canon.html`, `oa_faq_ftl.html`, `oa_faq_excluded.html`, Find 59).

Encodes the physical, information-theoretic, and technological axioms of Orion's Arm as exact
propositional clauses over explicit semantic predicates (without any scoring rubric), finds all
minimal unsatisfiable cores (exact minimal sets of canon statements that cannot jointly hold),
verifies satisfiability of the minimally weakened replacement axiom set, and computes the exact
technology status partition under both the raw and weakened axiom systems.
"""
import itertools
import json


def build_canon_system():
    """Return Boolean variables, canon axioms (each a list ofCNF clauses), and technology requirements."""
    # Semantic propositions:
    #   Lorentz_relativity       : P1 — laws of physics are Lorentz-boost invariant across inertial frames
    #   Chronology_causality     : P2 — no closed causal curves / pastward signaling
    #   No_FTL_signaling         : P3 — no controllable exterior signal has 0 < c dt < dx
    #   Shortcut_wormholes       : T5 + FTL_FAQ — traversable wormholes with exterior transit c dt < dx
    #                              exist and can be placed in relatively moving frames (no preferred frame)
    #   Wormholes_chronology_DAG : T5' — wormholes exist only when mouths share a non-time-machine causal
    #                              order (c dt >= dx externally OR Hawking/Visser backreaction destroys
    #                              any pair approaching the chronology horizon)
    #   QM_unitary_speed_limit   : P4 — quantum mechanics holds, implying Margolus-Levitin nu <= 2E/(pi hbar)
    #                              and Bremermann nu <= m c^2 / h at ALL spatial scales
    #   Bremermann_bypassed_subnm: I3 — Bremermann limit applies only down to ~1 nm and clarketech bypasses it
    #   Picotech_excluded        : PleaseNote + M14 — picotech/femtotech & sub-nm archailect substrates excluded
    #   Reversible_computing     : I1 — reversible Bennett/Fredkin gates approach 0 k_B T ln 2 heat per op
    #   Universal_sub100_eff     : T4 — NO computational or physical process can approach 100% thermal efficiency
    #   Carnot_erasure_bounds    : T4' — cyclic heat engines obey eta <= 1 - T_C/T_H and bit erasure >= k_B T ln 2
    #   Holographic_Bousso_bound : I4' — entropy crossing any light-sheet / boundary of area A is <= k_B A / (4 l_Pl^2)
    #   Wormhole_bus_circumvents : I2 — wormhole buses inside radius R carry unbounded entropy exceeding A / (4 l_Pl^2)
    #   Casimir_exotic_NEC_viol  : P5' — quantum fields permit NEC-violating stress-energy (subject to backreaction)
    #   Unconditional_macro_WH   : P5 — exotic stress-energy stabilizes arbitrary macroscopic throats against backreaction
    #   ADM_momentum_conserved   : P1_GR — isolated asymptotically flat systems conserve ADM 4-momentum & boost charge
    #   Unscreened_reactionless  : T5_raw — positive-ADM-mass ship cruises steadily at v > 0 with zero exhaust/flux
    #   Zero_ADM_void_ship       : T5_screened — subluminal warp enclosure with M_ADM,total = 0 (E_- >= M_ship c^2)

    theorems_of_physics = [
        # Theorem A (FTLTrilemma.lean: tachyonic_closed_loop):
        # Lorentz_relativity & Shortcut_wormholes -> ~No_FTL_signaling AND ~Chronology_causality
        ("THM_ANTITELEPHONE_SIGNAL", [("~Lorentz_relativity", "~Shortcut_wormholes", "~No_FTL_signaling")]),
        ("THM_ANTITELEPHONE_CTC", [("~Lorentz_relativity", "~Shortcut_wormholes", "~Chronology_causality")]),
        # Theorem B (Margolus-Levitin / Bremermann scale-independence from unitary QM):
        # QM_unitary_speed_limit -> ~Bremermann_bypassed_subnm
        ("THM_QM_SPEED_LIMIT", [("~QM_unitary_speed_limit", "~Bremermann_bypassed_subnm")]),
        # Internal OA canon clash: I3 motivates sub-nm clarketech bypass while PleaseNote/M14 ban sub-nm tech:
        # (Recorded also against oa_bremermann_limit.html which states Bremermann IS absolute in OA!)
        ("THM_BOUSSO_THROAT_AREA", [("~Holographic_Bousso_bound", "~Wormhole_bus_circumvents")]),
        # Theorem C (Bennett 1973 / Fredkin-Toffoli reversible computing):
        # Reversible_computing -> ~Universal_sub100_eff
        ("THM_BENNETT_REVERSIBLE", [("~Reversible_computing", "~Universal_sub100_eff")]),
        # Theorem D (Hawking 1992 / Kay-Radzikowski-Wald chronology horizon divergence):
        # Unconditional_macro_WH & Lorentz_relativity -> Shortcut_wormholes
        ("THM_BOOSTED_MOUTHS", [("~Unconditional_macro_WH", "~Lorentz_relativity", "Shortcut_wormholes")]),
        # Theorem E (MomentumLedger.lean: steady_cruise_classification):
        # ADM_momentum_conserved -> ~Unscreened_reactionless
        ("THM_ADM_LEDGER", [("~ADM_momentum_conserved", "~Unscreened_reactionless")]),
    ]

    raw_canon_axioms = {
        "P1_relativity": [[("Lorentz_relativity",)], [("ADM_momentum_conserved",)]],
        "P2_causality": [[("Chronology_causality",)]],
        "P3_no_FTL": [[("No_FTL_signaling",)]],
        "P4_quantum_mechanics": [[("QM_unitary_speed_limit",)]],
        "P5_macro_exotic_stability": [[("Casimir_exotic_NEC_viol",)], [("Unconditional_macro_WH",)]],
        "I1_reversible_computing": [[("Reversible_computing",)]],
        "I2_bekenstein_wormhole_circumvention": [[("Wormhole_bus_circumvents",)]],
        "I3_bremermann_nano_cutoff": [[("Bremermann_bypassed_subnm",)]],
        "I4_holographic_bound": [[("Holographic_Bousso_bound",)]],
        "T4_no_100pct_efficiency": [[("Universal_sub100_eff",)]],
        "T5a_shortcut_wormholes": [[("Shortcut_wormholes",)]],
        "T5b_unscreened_reactionless_drives": [[("Unscreened_reactionless",)]],
        "PleaseNote_no_picotech": [[("Picotech_excluded",)]],
    }

    weakened_canon_axioms = {
        "P1_relativity": [[("Lorentz_relativity",)], [("ADM_momentum_conserved",)]],
        "P2_causality": [[("Chronology_causality",)]],
        "P3_no_FTL": [[("No_FTL_signaling",)]],
        "P4_quantum_mechanics": [[("QM_unitary_speed_limit",)]],
        "P5_prime_casimir_exotic": [[("Casimir_exotic_NEC_viol",)]],
        "I1_reversible_computing": [[("Reversible_computing",)]],
        "I2_prime_throat_area_bekenstein": [[("Holographic_Bousso_bound",)], [("~Wormhole_bus_circumvents",)]],
        "I3_prime_universal_margolus_levitin": [[("QM_unitary_speed_limit",)], [("~Bremermann_bypassed_subnm",)]],
        "I4_prime_bousso_lightsheet": [[("Holographic_Bousso_bound",)]],
        "T4_prime_carnot_and_landauer": [[("Carnot_erasure_bounds",)], [("~Universal_sub100_eff",)]],
        "T5_prime_chronology_protected_godtech": [
            [("Wormholes_chronology_DAG",)],
            [("Zero_ADM_void_ship",)],
            [("~Shortcut_wormholes",)],
            [("~Unscreened_reactionless",)],
        ],
        "PleaseNote_no_picotech": [[("Picotech_excluded",)]],
    }

    technologies = {
        "Nanotech_bionano_hylonano": ["QM_unitary_speed_limit", "Carnot_erasure_bounds"],
        "Picotech_and_femtotech": ["~Picotech_excluded", "Bremermann_bypassed_subnm"],
        "Reversible_computronium_matrioshka_brains": [
            "QM_unitary_speed_limit",
            "Reversible_computing",
            "Carnot_erasure_bounds",
            "Holographic_Bousso_bound",
        ],
        "Unbounded_wormhole_bus_hypercomputation": ["Wormhole_bus_circumvents"],
        "Area_bounded_wormhole_bus": ["Wormholes_chronology_DAG", "Casimir_exotic_NEC_viol", "Holographic_Bousso_bound"],
        "Unrestricted_shortcut_Wormhole_Nexus": ["Shortcut_wormholes", "Chronology_causality", "Lorentz_relativity"],
        "Chronology_DAG_Wormhole_Nexus": ["Wormholes_chronology_DAG", "Casimir_exotic_NEC_viol", "Chronology_causality"],
        "External_magnetic_Displacement_Drive_steady_cruise": ["Unscreened_reactionless", "ADM_momentum_conserved"],
        "Encompassing_zero_ADM_Void_Ship_STL": ["Zero_ADM_void_ship", "Casimir_exotic_NEC_viol", "ADM_momentum_conserved"],
        "Superluminal_Alcubierre_warp_drive": ["~No_FTL_signaling"],
        "Hawking_Knot_and_kugelblitz_radiation_drive": ["QM_unitary_speed_limit", "ADM_momentum_conserved"],
        "Quantum_ansible_or_tachyon_radio": ["~No_FTL_signaling", "Lorentz_relativity", "Chronology_causality"],
    }

    return theorems_of_physics, raw_canon_axioms, weakened_canon_axioms, technologies


def extract_atoms(clauses):
    atoms = set()
    for clause in clauses:
        for lit in clause:
            atoms.add(lit[1:] if lit.startswith("~") else lit)
    return sorted(atoms)


def eval_lit(lit, env):
    return (not env[lit[1:]]) if lit.startswith("~") else env[lit]


def solve_cnf(clauses, extra_atoms=()):
    atoms = sorted(set(extract_atoms(clauses)) | set(extra_atoms))

    def backtrack(idx, env):
        for clause in clauses:
            undecided = False
            satisfied = False
            for lit in clause:
                name = lit[1:] if lit.startswith("~") else lit
                if name in env:
                    if eval_lit(lit, env):
                        satisfied = True
                        break
                else:
                    undecided = True
            if not satisfied and not undecided:
                return None
        if idx == len(atoms):
            return dict(env)
        var = atoms[idx]
        for val in (True, False):
            env[var] = val
            res = backtrack(idx + 1, env)
            if res is not None:
                return res
            del env[var]
        return None

    return backtrack(0, {})


def flatten_axiom_set(theorems, axiom_dict, subset_keys=None):
    clauses = []
    for _tname, tclauses in theorems:
        clauses.extend([tuple(c) for c in tclauses])
    keys = subset_keys if subset_keys is not None else list(axiom_dict.keys())
    for k in keys:
        for group in axiom_dict[k]:
            clauses.extend([tuple(c) for c in group])
    return clauses


def find_minimal_unsat_cores(theorems, axiom_dict):
    keys = list(axiom_dict.keys())
    cores = []
    for r in range(1, len(keys) + 1):
        for combo in itertools.combinations(keys, r):
            combo_set = set(combo)
            if any(prev.issubset(combo_set) for prev in cores):
                continue
            clauses = flatten_axiom_set(theorems, axiom_dict, combo)
            if solve_cnf(clauses) is None:
                cores.append(combo_set)
    return [sorted(c) for c in cores]


def main():
    theorems, raw_axioms, weakened_axioms, technologies = build_canon_system()

    raw_clauses = flatten_axiom_set(theorems, raw_axioms)
    raw_model = solve_cnf(raw_clauses)
    assert raw_model is None, "Raw canon axioms must be jointly inconsistent!"

    cores = find_minimal_unsat_cores(theorems, raw_axioms)
    assert len(cores) >= 5

    weak_clauses = flatten_axiom_set(theorems, weakened_axioms)
    all_tech_atoms = {lit.lstrip("~") for reqs in technologies.values() for lit in reqs}
    weak_model = solve_cnf(weak_clauses, extra_atoms=all_tech_atoms)
    assert weak_model is not None, "Weakened canon axioms must be jointly consistent!"

    tech_status = {}
    for tech, reqs in technologies.items():
        test_clauses = list(weak_clauses) + [(lit,) for lit in reqs]
        sat_witness = solve_cnf(test_clauses, extra_atoms=all_tech_atoms)
        tech_status[tech] = {
            "required_literals": reqs,
            "consistent_with_weakened_canon_and_physics": sat_witness is not None,
        }

    assert tech_status["Encompassing_zero_ADM_Void_Ship_STL"]["consistent_with_weakened_canon_and_physics"] is True
    assert tech_status["External_magnetic_Displacement_Drive_steady_cruise"]["consistent_with_weakened_canon_and_physics"] is False
    assert tech_status["Chronology_DAG_Wormhole_Nexus"]["consistent_with_weakened_canon_and_physics"] is True
    assert tech_status["Unrestricted_shortcut_Wormhole_Nexus"]["consistent_with_weakened_canon_and_physics"] is False
    assert tech_status["Area_bounded_wormhole_bus"]["consistent_with_weakened_canon_and_physics"] is True
    assert tech_status["Unbounded_wormhole_bus_hypercomputation"]["consistent_with_weakened_canon_and_physics"] is False

    out = {
        "raw_canon_satisfiable": False,
        "minimal_unsatisfiable_cores": cores,
        "weakened_canon_satisfiable": True,
        "weakened_canon_witness_assignment": weak_model,
        "technology_consistency_map": tech_status,
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

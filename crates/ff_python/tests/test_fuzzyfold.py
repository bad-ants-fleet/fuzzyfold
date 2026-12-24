"""Tests of the Python bindings: energies, structures and kinetics.

    cd crates/ff_python && maturin develop --release && pytest tests
"""

import pytest

import fuzzyfold as ff

HAIRPIN_SEQ = "GGGGAAACCCC"
HAIRPIN = "((((...))))"
OPEN = "..........."


# Energies

def test_viennarna_default_energy():
    # Turner 2004 at 37 C, as RNAeval -d2.
    assert ff.ViennaRNA().energy_of_structure(HAIRPIN_SEQ, HAIRPIN) == pytest.approx(-4.50)


def test_pseudoknot_energy_and_terms():
    model = ff.Fuzzyfold()
    seq, pk = "GCGAUUUCUGACCGCUUUUUUGUCAG", "[[[....(((((]]]......)))))"
    energy = model.energy_of_structure(seq, pk)
    assert energy == pytest.approx(-3.20)
    # The units of evaluation, or their parts: both sum to the energy.
    terms = model.energy_terms(seq, pk)
    assert sum(e for _, e in terms) == pytest.approx(energy)
    assert any(t.startswith("Pseudoknots") for t, _ in terms)
    parts = model.energy_terms(seq, pk, parts=True)
    assert sum(e for _, e in parts) == pytest.approx(energy)
    assert any(t.startswith("Pseudoknot 0") for t, _ in parts)


def test_strand_order_does_not_matter():
    model = ff.Fuzzyfold()
    a = model.energy_of_structure("GGGGAAA+UUUCCCC", "((((...+...))))")
    b = model.energy_of_structure("UUUCCCC+GGGGAAA", "...((((+))))...")
    assert a == pytest.approx(b)


def test_invalid_structure_raises():
    with pytest.raises(ValueError):
        ff.Fuzzyfold().energy_of_structure(HAIRPIN_SEQ, "((((...)))")


# Structures

def test_structure_functions():
    s = "((..[[..))..]]"
    assert ff.pairs(s) == [(0, 9), (1, 8), (4, 13), (5, 12)]
    assert ff.normalize("[(.)]") == "((.))"
    assert ff.density(s) == 2


def test_stems():
    # An H-type: two pseudostems.
    assert [kind for _, kind in ff.stems("[[[....(((((]]]......)))))")] == ["pseudostem", "pseudostem"]
    # A kissing complex: the kiss is a pseudostem, the hairpin stems are branches.
    stems = ff.stems("((((((..[[[[..))))))+((((((..]]]]..))))))")
    assert sorted(kind for _, kind in stems) == ["branch", "branch", "pseudostem"]
    # Crossing in the drawing only (three strands, no cycle): not listed.
    assert ff.stems("....[[[.((((.+]]]........+.......))))") == []


def test_pseudostems():
    # Kissing hairpins: the kiss, and the two hairpin stems as one pseudostem
    # through the open loop between them.
    stems = ff.pseudostems("((((((..[[[[..))))))....((((((..]]]]..))))))")
    assert sorted((min(ends), pairs) for pairs, ends in stems) == [((5, 14), 12), ((8, 35), 4)]


def test_units():
    # Pseudoknot-free: every loop is a unit of its own.
    assert all(kind == "loop" for kind, _ in ff.units("((...))..((...))"))
    # An H-type: one pseudoknot; the open loop is its only pseudoloop. The
    # stacks of its stems are regular loops.
    units = ff.units("[[[....(((((]]]......)))))")
    [loops] = [loops for kind, loops in units if kind == "pseudoknots"]
    assert [(gap, strained) for _, gap, strained in loops] == [("open", [False, True, True, True, False])]
    assert sum(kind == "loop" for kind, _ in units) == 6


# Kinetics

def test_trajectory():
    sim = ff.Simulator(k0=1e5)
    states = list(sim.simulate_trajectory(HAIRPIN_SEQ, start=OPEN, t_end=1e-3))
    assert states[0][0] == OPEN
    # (structure, energy, time, waiting time, flux); the times add up.
    for (_, _, t, tinc, _), (_, _, t_next, _, _) in zip(states, states[1:]):
        assert t + tinc == pytest.approx(t_next)
    assert states[-1][2] + states[-1][3] == pytest.approx(1e-3)


def test_cotranscriptional_trajectory_reaches_full_length():
    sim = ff.Simulator(k0=1e5)
    states = list(sim.simulate_trajectory(HAIRPIN_SEQ, t_ext=1e-4, t_end=1e-3))
    assert len(states[0][0]) < len(HAIRPIN_SEQ)
    assert len(states[-1][0]) == len(HAIRPIN_SEQ)


def test_ensemble_counts_all_simulations():
    times = ff.lin_log_times(t_sep=1e-5, t_end=1e-2, t_lin=5, t_log=5)
    ensemble = ff.Simulator().simulate_ensemble(HAIRPIN_SEQ, start=OPEN, times=times, num_sims=20)
    assert [t for t, _ in ensemble] == pytest.approx(times)
    assert all(sum(counts.values()) == 20 for _, counts in ensemble)


def test_timecourse_occupancies(tmp_path):
    ms = tmp_path / "hairpin.ms"
    ms.write_text(f">hairpin\n{HAIRPIN_SEQ}\n{HAIRPIN}\n.(((...))).\n")
    tc = ff.Simulator().simulate_timecourse(HAIRPIN_SEQ, start=OPEN, num_sims=10, macrostates=[ms])
    assert tc.names[:2] == ["Unassigned", "hairpin"]
    assert tc.occupancy().sum(axis=1) == pytest.approx(1.0)
    # Written and read again.
    tc.save(tmp_path / "run.tln")
    again = ff.Timecourse.read(tmp_path / "run.tln")
    assert again.occupancy() == pytest.approx(tc.occupancy())


def test_a_to_i_edit():
    # The A at 3 opposite the C at 14 in a 1x1 interior loop. With a rate
    # far above all others, the edit is the first move.
    seq, start = "GCGACGCAAAAGCGCCGC", "(((.(((....))).)))"
    sim = ff.Simulator(k0=1.0, k_atoi=1e12)
    trajectory = sim.simulate_trajectory(seq, start=start, t_end=1e-6)
    states = list(trajectory)
    assert states[1][0] == "(((((((....)))))))"
    assert trajectory.sequence == "GCGICGCAAAAGCGCCGC"


def test_explorer_includes_start():
    neighbors = ff.Explorer().explore(HAIRPIN_SEQ, HAIRPIN, delta=3.0)
    structures = [s for s, _ in neighbors]
    assert HAIRPIN in structures
    assert all(e <= neighbors[structures.index(HAIRPIN)][1] + 3.0 + 1e-9 for _, e in neighbors)

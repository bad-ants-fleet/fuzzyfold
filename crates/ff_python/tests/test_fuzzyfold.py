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


def pseudoknots(structure):
    """The loops and pseudostems of the units of pseudoknots."""
    return [(loops, stems) for kind, loops, stems in ff.units(structure) if kind == "pseudoknots"]


def test_units():
    # Pseudoknot-free: every loop is a unit of its own.
    assert all(kind == "loop" and not stems for kind, _, stems in ff.units("((...))..((...))"))
    # An H-type: one pseudoknot; the open loop is its only pseudoloop, with
    # three strained arcs between the four pseudostem ends. The stacks of
    # its stems are regular loops.
    units = ff.units("[[[....(((((]]]......)))))")
    [(loops, stems)] = pseudoknots("[[[....(((((]]]......)))))")
    assert [(gap, arcs) for _, gap, arcs in loops] == [("open", [(0, 0, 1), (0, 1, 2), (0, 2, 3)])]
    assert [len(pairs) for pairs, _, _, _ in stems] == [3, 5]
    assert sum(kind == "loop" for kind, _, _ in units) == 6


def test_pseudostems():
    # Kissing hairpins: the kiss, and the two hairpin stems as one pseudostem
    # through the open loop between them, a hinge between two rigid pieces.
    [(_, stems)] = pseudoknots("((((((..[[[[..))))))....((((((..]]]]..))))))")
    assert sorted((len(pairs), pieces, len(hinges)) for pairs, _, pieces, hinges in stems) \
        == [(4, [4], 0), (12, [6, 6], 1)]
    # Its pairs, from one end to the other.
    long = next(pairs for pairs, _, _, _ in stems if len(pairs) == 12)
    assert {long[0], long[-1]} == {(5, 14), (29, 38)}
    # A kissing complex: the hairpin stems are branches, not pseudostems.
    [(_, stems)] = pseudoknots("((((((..[[[[..))))))+((((((..]]]]..))))))")
    assert [len(pairs) for pairs, _, _, _ in stems] == [4]
    # Crossing in the drawing only (three strands, no cycle): no pseudoknots.
    assert pseudoknots("....[[[.((((.+]]]........+.......))))") == []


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


def test_deprecated_output_times():
    # The interface of 0.5 (until the Bio-protocol is out): t_end, t_lin,
    # t_log and t_sep give the output times of the command-line tools.
    sim = ff.Simulator(params="rna_turner_2004", k0=1e5)
    with pytest.warns(DeprecationWarning):
        old = sim.simulate_ensemble("GGGGAAAACCCC", "." * 12, t_end=1e-3, t_lin=5, t_log=5, num_sims=1)
    new = sim.simulate_ensemble("GGGGAAAACCCC", "." * 12, times=ff.lin_log_times(1e-4, 1e-3, 5, 5), num_sims=1)
    assert [t for t, _ in old] == [t for t, _ in new]
    with pytest.warns(DeprecationWarning):
        old = sim.simulate_timecourse("GGGGAAAACCCC", t_ext=1e-4, t_end=1e-3, num_sims=1)
    assert list(old.times) == ff.transcription_times(1e-4, 11, 1e-3)
    with pytest.raises(ValueError):
        sim.simulate_ensemble("GGGGAAAACCCC", "." * 12, times=[0.0, 1.0], t_end=1.0)


def test_deprecated_plotter(tmp_path):
    pytest.importorskip("matplotlib")
    tc = ff.Simulator().simulate_timecourse("GGGGAAAACCCC", "." * 12, num_sims=2)
    with pytest.warns(DeprecationWarning):
        path = ff.Plotter.plot_timecourse(tc, str(tmp_path / "tc"), title="tc", show=False, fig_w=4)
    assert path.endswith("tc.pdf") and (tmp_path / "tc.pdf").exists()


def test_kinetics_models():
    # As --model of the tools: ViennaRNA with Turner 2004 by default.
    seq, s = "GGGGAAAACCCC", "((((....))))"
    vrna = ff.Explorer(model="viennarna").explore(seq, s, delta=0.0)
    assert any(e == ff.ViennaRNA().energy_of_structure(seq, s) for _, e in vrna)
    ff.Simulator(model="viennarna", params="rna_extended")
    with pytest.raises(ValueError):
        ff.Simulator(model="hotknots")


def test_explorer_includes_start():
    neighbors = ff.Explorer().explore(HAIRPIN_SEQ, HAIRPIN, delta=3.0)
    structures = [s for s, _ in neighbors]
    assert HAIRPIN in structures
    assert all(e <= neighbors[structures.index(HAIRPIN)][1] + 3.0 + 1e-9 for _, e in neighbors)

#!/usr/bin/env python3
"""The workflow of README.sh with the fuzzyfold Python package: macrostates
of the pfl riboswitch intermediates, and their occupancies during and 30 s
after the cotranscriptional folding of the first 85 nucleotides (Figure 2
of Hartung, Guerguerian, Badelt, 2027).

    python pfl_riboswitch_timecourse.py [num_sims]

Requires fuzzyfold with matplotlib: pip install "fuzzyfold[plot]"
"""

import sys

import fuzzyfold as ff
from fuzzyfold.plotting import plot_timecourse

seq = "AUAUUAGAUAUUAGUCAUAUGACUGACGGAAGUGGAGUUACCACAUGAAGUAUGACUAGGCAUAUUAUCUUAUAUGCCACAAAAA"
structures = {
    "IH1":          "...........(((((....)))))............................................................",
    "IH1_P2":       "...........(((((....)))))......((((.....)))).........................................",
    "P1_P2":        "...........(((((((((...........((((.....)))).....)))))))))...........................",
    "P1_P2_linker": "...........(((((((((...........((((.....)))).....)))))))))(((((((......))))))).......",
    "pre_M1":       "..........((((((....)))))).....((((.....))))..((((((((......)))))).))................",
    "M1":           "((((.(((((((((((....)))))).....((((.....)))).....(((((......)))))))))).))))..........",
}
deltas = {"IH1": 1.2, "IH1_P2": 1.5, "P1_P2": 3.0, "P1_P2_linker": 6.0, "pre_M1": 3.1, "M1": 5.0}
num_sims = int(sys.argv[1]) if len(sys.argv) > 1 else 1000

# The model of ViennaRNA 2.8 with Turner 2004 (--model viennarna of the tools).
model, celsius = "viennarna", 37.0

# Macrostates: the intermediates and their neighbors within an energy range.
explorer = ff.Explorer(model=model, celsius=celsius)
for name, structure in structures.items():
    explorer.explore(seq, structure, delta=deltas[name], sorted=True, name=name,
                     output=f"py-{name}.ms")
macrostates = [f"py-{name}.ms" for name in structures]

# From the first nucleotide at 50 nt/s, then 30 s at full length: one output
# time per extension, then 50 in log space (the default of ff-timecourse).
t_ext, t_end = 0.02, 30.0
times = ff.transcription_times(t_ext, len(seq) - 1, t_end)

simulator = ff.Simulator(model=model, celsius=celsius, k0=1e5, k3ws=1e5)
tc = simulator.simulate_timecourse(seq, t_ext=t_ext, times=times, num_sims=num_sims,
                                   macrostates=macrostates, output="pfl_85_py")

plot_timecourse(tc, "pfl_85_py.pdf", lin_ticks=5, log_ticks=5,
                title="cotranscriptional pfl riboswitch kinetics up to 85 nt")
print(f"Wrote pfl_85_py.tln, pfl_85_py.nxy and pfl_85_py.pdf ({tc.num_sims} simulations)")

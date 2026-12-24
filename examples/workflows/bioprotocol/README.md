# Analyzing kinetic secondary structure ensembles with fuzzyfold

The workflow of Hartung, Guerguerian and Badelt (Bio-protocol, 2027):
cotranscriptional folding of the first 85 (and 60) nucleotides of the pfl
riboswitch.

| File | Content |
|---|---|
| `pfl_85.na`, `pfl_60.na` | the sequence, 85 and 60 nt |
| `pfl-*.na` | the intermediates of Figure 1 (IH1, IH1_P2, P1_P2, P1_P2_linker, pre_M1, M1) |
| `pfl60-*.na` | IH1, IH1_P2 and P1_P2 truncated to 60 nt, for Figure 3 |
| `README.sh` | the command-line workflow (Sections 5.3 to 5.5) |
| `pfl_riboswitch_timecourse.py` | the Python workflow (Section 5.6) |

```bash
bash README.sh
python pfl_riboswitch_timecourse.py [num_sims]
```

The results use the model of ViennaRNA 2.8 with Turner 2004 throughout:
`--model viennarna` for the command-line tools, `model="viennarna"` in
Python (see [Energy models](../../../README.md#energy-models)).

With 1000 trajectories per simulation, as in the protocol, the run takes
long on a small machine: 40 trajectories took 49 minutes on 2 cores. With
40 trajectories, the occupancies were close to those of the protocol: at
85 nt, M1 0.90 at the end of transcription and P1_P2_linker 0.57 after
30 s; at 60 nt, P1_P2 0.60 after 30 s.

## Temporary notes for reviewers

The protocol was written with fuzzyfold 0.5.0. This directory works with
0.6.0, which changed some defaults and interfaces, and those changes will
be updated in the final manuscript:

- **Default energy model for the command-line tools and Python.** In v0.5.0
  the defaults for energy model and parameters of the command-line tools
  and of the Python interface were not consistent. All results here use
  the model of ViennaRNA with Turner 2004 consistently: `--model viennarna`
  for the command-line tools, `model="viennarna"` in Python.

- **A Turner 2004 triloop.** The triloop GUUAC was listed by mistake as CUUAC
  in v0.5.0. The pfl sequence contains GUUAC, so energies of structures with
  that triloop differ slightly from v0.5.0.

- **Output times in Python.** v0.6.0 takes a list of output times
  (`times=`, e.g. from `fuzzyfold.transcription_times` or
  `fuzzyfold.lin_log_times`) instead of `t_end`, `t_lin`, `t_log` and
  `t_sep`. The old parameters still work, with a DeprecationWarning, and
  give the same output times as the command-line tools.

- **Plotter.** `ff.Plotter.plot_timecourse` became
  `fuzzyfold.plotting.plot_timecourse`; the old call still works, with a
  DeprecationWarning.

- **DRF times.** The example in Section 5.1 shows times with three
  decimals: 0.5.0 rounded the times of .drf files, so that all times below
  0.0005 were written as 0.000. 0.6.0 writes them in scientific notation.

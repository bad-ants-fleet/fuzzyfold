#!/usr/bin/env bash

# Reproduce results -- fuzzyfold
#
# Hartung, Guerguerian, Badelt: Analyzing kinetic secondary structure
# ensembles with fuzzyfold (Bio-protocol, 2027). Cotranscriptional folding
# of the first 85 (and 60) nucleotides of the pfl riboswitch.
#
# The protocol uses Turner 2004 parameters: --model viennarna (the model of
# ViennaRNA 2.8 with Turner 2004). The Python version is
# pfl_riboswitch_timecourse.py.

## A first look: 50 cotranscriptional trajectories at 50 nt/s, stopped
## shortly after the last nucleotide (view pfl_85.drf with DrForna).
ff-ensemble --model viennarna --k0 1e5 --k3ws 1e5 --t-ext 0.02 --t-end 0.02 \
    --output pfl_85 --num-sims 50 pfl_85.na

## Macrostates: the intermediates and their neighbors within an energy range.
ff-explore --model viennarna --sorted --delta 1.2 pfl-IH1.na > pfl-IH1.ms
ff-explore --model viennarna --sorted --delta 1.5 pfl-IH1_P2.na > pfl-IH1_P2.ms
ff-explore --model viennarna --sorted --delta 3.1 pfl-pre_M1.na > pfl-pre_M1.ms
ff-explore --model viennarna --sorted --delta 3.0 pfl-P1_P2.na > pfl-P1_P2.ms
ff-explore --model viennarna --sorted --delta 5.0 pfl-M1.na > pfl-M1.ms
ff-explore --model viennarna --sorted --delta 6.0 pfl-P1_P2_linker.na > pfl-P1_P2_linker.ms

## Macrostate occupancies during transcription and 30 s after it (Figure 2).
## Repeated calls add to pfl_85.tln; the protocol uses 1000 trajectories.
ff-timecourse --model viennarna --k0 1e5 --k3ws 1e5 --t-ext 0.02 --t-end 30 \
    --output pfl_85 --macrostates pfl-*.ms --num-sims 1000 pfl_85.na

## The same for the first 60 nucleotides (Figure 3), with the macrostates
## that exist at that length.
ff-explore --model viennarna --sorted --delta 1.2 pfl60-IH1.na > pfl60-IH1.ms
ff-explore --model viennarna --sorted --delta 1.5 pfl60-IH1_P2.na > pfl60-IH1_P2.ms
ff-explore --model viennarna --sorted --delta 3.0 pfl60-P1_P2.na > pfl60-P1_P2.ms
ff-timecourse --model viennarna --k0 1e5 --k3ws 1e5 --t-ext 0.02 --t-end 30 \
    --output pfl_60 --macrostates pfl60-*.ms --num-sims 1000 pfl_60.na

## Publication-style plots (fuzzyfold Python package with matplotlib:
## pip install "fuzzyfold[plot]", see crates/ff_python).
python -m fuzzyfold.plotting pfl_85.tln --t-ext 0.02 --seq-length 85 \
    --title "cotranscriptional pfl riboswitch kinetics up to 85 nt" -o pfl_85 -f pdf
python -m fuzzyfold.plotting pfl_60.tln --t-ext 0.02 --seq-length 60 \
    --title "cotranscriptional pfl riboswitch kinetics up to 60 nt" -o pfl_60 -f pdf

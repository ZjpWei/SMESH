#!/bin/bash
# Stage 2 simulation, one replicate (Analysis/2_simulation_stage2.R): MaAsLin3
# summary statistics, then SMESH with G chosen from 1 to 5 by the smallest GIC.
# Arguments, one line of number.txt: <s> <Ka.per> <pos.pt> <u> <scenario>

## The R script reads Simulation/Data and writes Simulation/Sim_CRC_stage2,
## relative to the project root.  In the job, Simulation/Data links to the
## transferred Data folder and Simulation/Sim_CRC_stage2 to the folder that
## HTCondor returns.
mkdir -p Simulation Sim_CRC_stage2
ln -s ../Data Simulation/Data
ln -s ../Sim_CRC_stage2 Simulation/Sim_CRC_stage2

Rscript Analysis/2_simulation_stage2.R $1 $2 $3 $4 $5 MaAsLin3

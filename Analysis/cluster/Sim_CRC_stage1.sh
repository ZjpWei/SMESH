#!/bin/bash
# Stage 1 simulation, one replicate (Analysis/1_simulation_stage1.R):
# SMESH-PALM at the true G, True-cluster FE, SKM + FE, SHC + FE and Melody.
# Arguments, one line of number.txt: <s> <Ka.per> <pos.pt> <u> <scenario>

## The R script reads Simulation/Data and writes Simulation/Sim_CRC_stage1,
## relative to the project root.  In the job, Simulation/Data links to the
## transferred Data folder and Simulation/Sim_CRC_stage1 to the folder that
## HTCondor returns.
mkdir -p Simulation Sim_CRC_stage1
ln -s ../Data Simulation/Data
ln -s ../Sim_CRC_stage1 Simulation/Sim_CRC_stage1

Rscript Analysis/1_simulation_stage1.R $1 $2 $3 $4 $5

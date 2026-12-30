# DLCA_model
Final project for the course in Cooperative and Critical Phenomena at the University of the Balearic Islands, A.Y. 2025/26. In this repository you will find:
- the presentation for the project (contains animations)
- the source code of the simulations

## Abstract
The DLCA model is a model for reversible aggregation. The aim of this project was to reproduce the results of the paper[1]. The presentation, which also comes in a pdf version, gives an accurate account of the theory and the scope of the project

## Codes
There are four Python scripts
- `test_frag_v2.py`: studies the behavior of the steady state
- `test_frag_v3_meanconfig.py`: reproduces the dynamic results, performing simulations and plotting the behavior of relevant quantities over time (cluster size $s$ and number of clusters $n$). reproduces also universal scaling laws
- `test_frag_v4_mean_k.py`: reproduces appropriate power laws (and checks them with linear fits)
- `aniforpres.py` reproduces a sample animation of the simulated system, showing explicitly a slow example in which it is possible to see the particles joining or breaking.

## References
[1] T. Sintes, R. Toral, and A. Chakrabarti, _Reversible aggregation in an off-lattice particle-coalescence model: Dynamical and steady-state scaling behavior_ (1992) In Phys. Rev. A 46, 2039 

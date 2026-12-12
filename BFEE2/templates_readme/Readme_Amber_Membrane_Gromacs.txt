Amber membrane system, geometrical route (GROMACS 2024+ with Colvars)

Run gmx grompp and gmx mdrun from each stage directory so that the
relative paths in the MDP and Colvars files resolve correctly. Use the
corresponding *_gmx.top and *_gmx.gro for each system. After minimization,
use its final coordinates to equilibrate. Start ABF from equilibrated states.
When RMSD is disabled, omit stages 001 and 008, including the cpptraj commands.

000_eq: minimize and equilibrate ../complex_gmx using 000.1_min.mdp and
000.2_eq.mdp. Check the restraint centers against the equilibrated values.
001_RMSDBound through 006_PolarPhi: use the stage's *_abf.mdp with the
same topology. Check restraint centers before proceeding to the next stage.
007_r: use complex_largeBox_gmx and its own index. Run 007.1_min.mdp,
007.2_eq.mdp and 007.3_abf.mdp in order.

008_RMSDUnbound: from this directory run
    cpptraj -i 008.0.1_removeProtein.cpptraj
    python 008.0.2_genGromacsTop.py
The first command removes the selected protein and membrane residues.
Do not edit the mask without regenerating ligandOnly.ndx and ligandOnly.xyz.
Check net charge and solvent relaxation after stripping. Use ligandOnly_gmx.top
and ligandOnly_gmx.gro with 008.1_min.mdp, then 008.2_eq.mdp and 008.3_abf.mdp.

ABF MDPs select colvars_1.dat by default. For multiple windows, set
colvars-configfile to the corresponding colvars_N.dat in a separate copy
of the MDP before grompp for each window. Use distinct output prefixes.

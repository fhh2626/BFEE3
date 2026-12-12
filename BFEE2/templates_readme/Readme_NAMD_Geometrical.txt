To calculate the binding free energy:
If RMSD is disabled, skip 001_RMSDBound and 008_RMSDUnbound.

1.1   run 000_eq/000.1_eq.conf
1.2.  (optionally) run 000_eq/000.2_updateCenters.py
      (If this is done, then there is usually no need to change restraining centers
       after steps 3.x.)
2.    run 001_RMSDBound/001_abf_1.conf
3.1.  run 002_EulerTheta/002_abf_1.conf
3.2.  change restraining center of "eulerTheta" in
      003_EulerPhi/colvars_1.in to
      the CV value corresponding to dG=0 in 
      002_EulerTheta/output/abf_1.czar.pmf,
3.3.  run 003_EulerPhi/003_abf_1.conf
3.4.  similarly, change "eulerTheta" and "eulerPhi" in 
      004_EulerPsi/colvars_1.in
3.5.  run 004_EulerPsi/004_abf_1.conf
3.6.  change 005_PolarTheta/colvars_1.in correspondingly
3.7.  run 005_PolarTheta/005_abf_1.conf
3.8.  change 006_PolarPhi/colvars_1.in correspondingly
3.9.  run 006_PolarPhi/006_abf_1.conf
3.10. change 007_r/colvars_eq.in and 007_r/colvars_1.in correspondingly
3.11. For CHARMM only, if no large box was provided and VMD was not linked,
      run 007_r/007.0_solvate.tcl using VMD.
3.12. run 007_r/007.1_eq.conf
3.13. run 007_r/007.2_abf_1.conf
4.1.  CHARMM user:
        (if you didn't link BFEE with VMD before generating inputs)
        In 008_RMSDUnbound, run 008.0.1_removeProtein.tcl using VMD.
        If present, run 008.0.2_neutrilize.tcl next.
      Amber user:
        In 008_RMSDUnbound, run cpptraj -i 008.0.1_removeProtein.cpptraj
        For membrane systems this removes protein and membrane residues only.
        BFEE writes ligandOnly.xyz and ligandOnly.ndx in the stripped atom order.
        Do not change the strip mask without regenerating both reference files.
        For GROMACS conversion, next run python 008.0.2_genGromacsTop.py.
4.2.  run 008_RMSDUnbound/008.1_eq.conf
4.3.  run 008_RMSDUnbound/008.2_abf_1.conf
(steps 2-4 can be done in parallel)
5.    do post-treatment using BFEE
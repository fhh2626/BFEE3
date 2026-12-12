To calculate the binding free energy:

1.1.  run 000_eq/000.1_eq.conf
1.2.  (optional) run 000.3_updateCenters.py from 000_eq.
1.3.  If you ran step 1.2 and 000_eq/000.1_eq2_re-eq.conf exists, run it
      before steps 2 and 3. The updated configurations require its eq2 output.
2.    For lambdaABF, run 001_MoleculeBound/001_lambdaABF.conf instead of 2.1 and 2.2.
      For double-wide FEP, run 001_MoleculeBound/001_fep_doubleWide.conf instead.
2.1.  run 001_MoleculeBound/001.1_fep_backward.conf
2.2.  run 001_MoleculeBound/001.2_fep_forward.conf
3.1.  run 002_RestraintBound/002.1_ti_backward.conf
3.2.  run 002_RestraintBound/002.2_ti_forward.conf
4.1.  Prepare the ligand-only system from the BFEE directory.
      CHARMM:
        If VMD was configured, BFEE runs the scripts automatically during input generation.
        Otherwise, run the following scripts in VMD in this order:
          002.3.1_removeProtein.tcl
          002.3.2_neutrilize.tcl (only if generated for neutralization)
      Amber:
        Run cpptraj -i 002.3.1_removeProtein.cpptraj
4.2.  run 000_eq/000.2_eq_ligandOnly.conf
      For lambdaABF, run 003_MoleculeUnbound/003_lambdaABF.conf instead of 4.3 and 4.4.
      For double-wide FEP, run 003_MoleculeUnbound/003_fep_doubleWide.conf instead.
4.3.  run 003_MoleculeUnbound/003.1_fep_backward.conf
4.4.  run 003_MoleculeUnbound/003.2_fep_forward.conf
5.    If RMSD restraints are disabled, skip steps 5.1 and 5.2.
5.1.  run 004_RestraintUnbound/004.1_ti_backward.conf
5.2.  run 004_RestraintUnbound/004.2_ti_forward.conf
(After step 4.2, steps 4.3-4.4 and step 5 can run in parallel.)
6.    do post-treatment using BFEE
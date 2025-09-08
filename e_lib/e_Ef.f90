SUBROUTINE e_Ef(E_fermi)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_bcast
  USE mp_images, ONLY: intra_image_comm
  USE ener, ONLY: ef, eband
  USE io_global, ONLY: stdout, ionode_id
  USE fixed_occ, ONLY: one_atom_occupations
  USE klist, ONLY: two_fermi_energies, lgauss, ltetra
  USE ener, ONLY: ef, ef_up, ef_dw, ef_cond
  USE two_chem, ONLY: twochem
  USE add_dmft_occ, ONLY: dmft
  IMPLICIT NONE
  REAL(DP), INTENT(OUT) :: E_fermi
  REAL(dp) :: ehomo, elumo
  !
  IF (lgauss .OR. ltetra) THEN
    !
    ! ... presumably a metal: print Fermi energy
    !
    IF (two_fermi_energies) THEN
      E_fermi = (ef_up + ef_dw)/2
    ELSE
      E_fermi = ef
    END IF
    !
  ELSE IF (.NOT. one_atom_occupations) THEN
    !
    ! ... presumably not a metal: print HOMO (and LUMO if available)
    !
    CALL get_homo_lumo(ehomo, elumo)
    !
    IF (elumo < 1D+6) THEN
      E_fermi = (ehomo + elumo)/2
    ELSE
      E_fermi = ehomo
    END IF
    !
  END IF
  CALL mp_bcast(E_fermi, ionode_id, intra_image_comm)
END SUBROUTINE e_Ef

MODULE e_Ef
  USE kinds, ONLY: DP
  USE e_const, ONLY: inf_real
  IMPLICIT NONE
  PUBLIC
  REAL(DP)::temperature = 0.0_DP !< temperature in K
  REAL(DP)::degauss !< Fermi-Dirac distribution factor
  REAL(DP)::E_fermi = inf_real !< Fermi energy in Ry
CONTAINS
  SUBROUTINE e_Ef_setup()
    USE constants, ONLY: RYTOEV
    USE io_files, ONLY: stdout
    IF (E_fermi == inf_real) THEN
      CALL e_calc_Ef()
      WRITE (stdout, 7523), E_fermi*RYTOEV, "(from PW output)"
    ELSE
      WRITE (stdout, 7523) E_fermi, "(from input)"
      E_fermi = E_fermi/RYTOEV
    END IF
    !
    CALL e_calc_degauss()
7523 FORMAT(5X, "Fermi Energy (eV): ", F10.4, " ", A/)
  END SUBROUTINE e_Ef_setup
  ! ================================================== !
  SUBROUTINE e_calc_Ef()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE ener, ONLY: ef
    USE io_global, ONLY: ionode_id
    USE fixed_occ, ONLY: one_atom_occupations
    USE klist, ONLY: two_fermi_energies, lgauss, ltetra
    USE ener, ONLY: ef, ef_up, ef_dw
    IMPLICIT NONE
    REAL(DP) :: ehomo, elumo
    !
    IF (lgauss .OR. ltetra) THEN
      ! ... presumably a metal
      IF (two_fermi_energies) THEN
        E_fermi = (ef_up + ef_dw)/2
      ELSE
        E_fermi = ef
      END IF
    ELSE IF (.NOT. one_atom_occupations) THEN
      ! ... presumably not a metal: HOMO (and LUMO if available)
      CALL get_homo_lumo(ehomo, elumo)
      !
      IF (elumo < 1D+6) THEN
        E_fermi = (ehomo + elumo)/2
      ELSE
        E_fermi = ehomo
      END IF
    END IF
    CALL mp_bcast(E_fermi, ionode_id, intra_image_comm)
  END SUBROUTINE e_calc_Ef
  ! ================================================== !
  SUBROUTINE e_calc_degauss()
    USE constants, ONLY: K_BOLTZMANN_RY
    IF (temperature == 0.0_DP) THEN
      degauss = 1.0D-12 !< small value
    END IF
    degauss = 1.0_DP/(temperature*K_BOLTZMANN_RY)
  END SUBROUTINE e_calc_degauss
  ! ================================================== !
  FUNCTION e_get_wg(ibnd, iks) RESULT(wg)
    USE klist, ONLY: wk
    USE wvfct, ONLY: et
    REAL(DP)::wg
    INTEGER, INTENT(IN)::ibnd, iks
    REAL(DP), EXTERNAL::wgauss
    wg = wgauss((E_fermi - et(ibnd, iks))*degauss, -99)*wk(iks)
  END FUNCTION e_get_wg
END MODULE e_Ef

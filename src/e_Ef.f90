MODULE e_Ef
  USE kinds, ONLY: DP
  USE i_const, ONLY: inf_real
  IMPLICIT NONE
  PUBLIC
  REAL(DP)::temperature = 0.0_DP !< temperature in K
  REAL(DP)::degauss !< Fermi-Dirac distribution factor
  REAL(DP)::E_fermi = inf_real
  !< Fermi energy in eV (input)
  !< Fermi energy in Ry (calculation)

  !... energy grid
  INTEGER::E_cnt = 0
  REAL(DP)::E_min, E_max
  REAL(DP), ALLOCATABLE::E_ie(:), E_ie_Ry(:)

  INTERFACE e_get_fnk
    MODULE PROCEDURE e_get_fnk_nk, e_get_fnk_Ef, e_get_fnk_ie
  END INTERFACE e_get_fnk
  INTERFACE e_get_wg
    MODULE PROCEDURE e_get_wg_nk, e_get_wg_fnk, e_get_wg_enk
  END INTERFACE e_get_wg

CONTAINS
  SUBROUTINE e_Ef_setup()
    USE constants, ONLY: RYTOEV
    USE io_files, ONLY: stdout
    INTEGER::ie

    !... E_fermi: eV to Ry
    IF (E_fermi == inf_real) THEN
      CALL e_calc_Ef()
      WRITE (stdout, 7523), E_fermi*RYTOEV, "(from PW output)"
    ELSE
      WRITE (stdout, 7523) E_fermi, "(from input)"
      E_fermi = E_fermi/RYTOEV
    END IF
    CALL e_calc_degauss()

    !... E_grid
    IF (E_cnt /= 0) THEN
      CALL errore('i_berry_init', 'E_min is larger than E_max.', E_min >= E_max)
      ! Emin_Ry = E_min/RYTOEV + E_fermi
      ! Emax_Ry = E_max/RYTOEV + E_fermi
      ALLOCATE (E_ie(E_cnt), E_ie_Ry(E_cnt))
      IF (E_cnt == 1) THEN
        IF (E_min /= E_max) THEN
          WRITE (stdout, *) "Warning: E_cnt=1 but E_min/=E_max. Using average value."
        END IF
        E_ie(1) = (E_min + E_max)/2
      ELSE
        DO ie = 1, E_cnt
          E_ie(ie) = E_min + (E_max - E_min)*(ie - 1)/(E_cnt - 1)
        END DO
      END IF
      E_ie_Ry = E_ie/RYTOEV + E_fermi
    END IF
7523 FORMAT(5X, "Fermi Energy (eV): ", F10.4, " ", A)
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
    USE io_global, ONLY: stdout
    IF (temperature == 0.0_DP) THEN
      degauss = 1.0D-12 !< small value
    END IF
    degauss = temperature*K_BOLTZMANN_RY
    WRITE (stdout, '(5X,A,ES13.5E3)') "- temperature(K): ", temperature
    WRITE (stdout, '(5X,A,ES13.5E3)') "- degauss(Ry): ", degauss
  END SUBROUTINE e_calc_degauss
  ! ================================================== !
  FUNCTION e_get_fnk_nk(ibnd, iks) RESULT(fnk)
    USE wvfct, ONLY: et
    REAL(DP)::fnk
    INTEGER, INTENT(IN)::ibnd, iks
    REAL(DP), EXTERNAL::wgauss
    fnk = wgauss((E_fermi - et(ibnd, iks))/degauss, -99)
  END FUNCTION e_get_fnk_nk
  FUNCTION e_get_wg_nk(ibnd, iks) RESULT(wg)
    USE klist, ONLY: wk
    REAL(DP)::wg
    INTEGER, INTENT(IN)::ibnd, iks
    wg = e_get_fnk_nk(ibnd, iks)*wk(iks)
  END FUNCTION e_get_wg_nk

  FUNCTION e_get_fnk_Ef(Ef, ibnd, iks) RESULT(fnk)
    USE wvfct, ONLY: et
    REAL(DP)::fnk
    REAL(DP), INTENT(IN)::Ef
    INTEGER, INTENT(IN)::ibnd, iks
    REAL(DP), EXTERNAL::wgauss
    fnk = wgauss((Ef - et(ibnd, iks))/degauss, -99)
  END FUNCTION e_get_fnk_Ef
  FUNCTION e_get_wg_fnk(Ef, ibnd, iks) RESULT(wg)
    USE klist, ONLY: wk
    REAL(DP)::wg
    REAL(DP), INTENT(IN)::Ef
    INTEGER, INTENT(IN)::ibnd, iks
    wg = e_get_fnk_Ef(Ef, ibnd, iks)*wk(iks)
  END FUNCTION e_get_wg_fnk

  FUNCTION e_get_fnk_ie(ie, ibnd, iks) RESULT(fnk)
    USE wvfct, ONLY: et
    REAL(DP)::fnk
    INTEGER, INTENT(IN)::ie
    INTEGER, INTENT(IN)::ibnd, iks
    REAL(DP), EXTERNAL::wgauss
    fnk = wgauss((E_ie_Ry(ie) - et(ibnd, iks))/degauss, -99)
  END FUNCTION e_get_fnk_ie
  FUNCTION e_get_wg_enk(ie, ibnd, iks) RESULT(wg)
    USE klist, ONLY: wk
    REAL(DP)::wg
    INTEGER, INTENT(IN)::ie
    INTEGER, INTENT(IN)::ibnd, iks
    wg = e_get_fnk_ie(ie, ibnd, iks)*wk(iks)
  END FUNCTION e_get_wg_enk
END MODULE e_Ef

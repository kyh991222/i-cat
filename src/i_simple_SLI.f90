SUBROUTINE i_simple_sli_init()
  USE kinds, ONLY: DP
  USE e_wvfct, ONLY: nks, nbnd
  USE i_simple_vars, ONLY: var_nk
  IMPLICIT NONE

  ALLOCATE (var_nk(3, nbnd, nks))
  var_nk = 0.0_DP
END SUBROUTINE i_simple_sli_init

SUBROUTINE i_simple_sli_body()
  USE kinds, ONLY: DP
  USE wavefunctions, ONLY: evc
  USE e_wvfct, ONLY: npwx, npol, nbnd, iks
  USE e_Ef, ONLY: e_get_wg
  USE i_ppsi, ONLY: i_compute_pmat
  USE i_angular, ONLY: i_SLI_diag
  USE i_simple_vars, ONLY: var_nk, var_pol

  IMPLICIT NONE

  INTEGER::ibnd
  COMPLEX(DP)::p_psi(npwx*npol, nbnd, 3)
  COMPLEX(DP)::p_mat(nbnd, nbnd, 3)
  REAL(DP)::SLI_mat(nbnd, 3)
  REAL(DP)::wg

  p_mat = (0.0_DP, 0.0_DP)
  SLI_mat = 0.0_DP

  CALL i_compute_pmat(evc, p_psi, p_mat)
  CALL i_SLI_diag(p_mat, SLI_mat)

  DO ibnd = 1, nbnd
    wg = e_get_wg(ibnd, iks)

    IF (wg > 1.0D-12) &
      var_pol(1:3) = var_pol(1:3) &
                     + wg*SLI_mat(ibnd, 1:3)

    var_nk(1:3, ibnd, iks) = SLI_mat(ibnd, 1:3)
  END DO

END SUBROUTINE i_simple_sli_body

SUBROUTINE i_simple_sli_fin()
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_pools, ONLY: inter_pool_comm
  USE io_files, ONLY: stdout, ionode
  USE klist, ONLY: nkstot
  USE lsda_mod, ONLY: isk
  USE e_wvfct, ONLY: nbnd, nks, lsda
  USE i_simple_vars, ONLY: var_nk, var_pol

  IMPLICIT NONE

  INTEGER::ibnd, iks, ikup, ikdw, idx
  INTEGER, PARAMETER::iunit1 = 152, iunit2 = 153
  REAL(DP)::sli(3, nbnd, nkstot)

  CALL mp_sum(var_pol, inter_pool_comm)
  CALL poolcollect(3*nbnd, nks, var_nk, nkstot, sli)

  IF (.NOT. ionode) THEN
    DEALLOCATE (var_nk)
    RETURN
  END IF

  IF (.NOT. lsda) THEN
    OPEN (unit=iunit1, file='SLI.dat')
    WRITE (iunit1, '(A)') '# Units: hbar (relativistic SLI field)'
    WRITE (iunit1, '(A)') '# ibnd, iks, SLI'

    DO ibnd = 1, nbnd
      DO iks = 1, nkstot
        WRITE (iunit1, '(I5, I5, 3F15.6)') &
          ibnd, iks, sli(1:3, ibnd, iks)
      END DO
    END DO

    CLOSE (iunit1)

  ELSE
    OPEN (unit=iunit1, file='SLI.up.dat')
    OPEN (unit=iunit2, file='SLI.dw.dat')

    WRITE (iunit1, '(A)') '# Units: hbar (SLI)'
    WRITE (iunit2, '(A)') '# Units: hbar (SLI)'
    WRITE (iunit1, '(A)') '# ibnd, iks, SLI'
    WRITE (iunit2, '(A)') '# ibnd, iks, SLI'

    DO ibnd = 1, nbnd
      ikup = 0
      ikdw = 0

      DO iks = 1, nkstot
        IF (isk(iks) == 1) THEN
          ikup = ikup + 1
          WRITE (iunit1, '(I5, I5, 3F15.6)') &
            ibnd, ikup, sli(1:3, ibnd, iks)
        ELSE
          ikdw = ikdw + 1
          WRITE (iunit2, '(I5, I5, 3F15.6)') &
            ibnd, ikdw, sli(1:3, ibnd, iks)
        END IF
      END DO
    END DO

    CLOSE (iunit1)
    CLOSE (iunit2)
  END IF

  DEALLOCATE (var_nk)

  WRITE (stdout, '(5X, A, 3F15.6)') &
    'Simple SLI:', (var_pol(idx), idx=1, 3)

END SUBROUTINE i_simple_sli_fin

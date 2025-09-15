!> Ref. PW/src/sum_band.f90
SUBROUTINE e_get_rho(rho_loc, nrxxs_loc, w1_loc, psic_loc)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  REAL(DP), INTENT(INOUT):: rho_loc(nrxxs_loc)
  INTEGER, INTENT(IN) :: nrxxs_loc
  REAL(DP), INTENT(IN) :: w1_loc
  COMPLEX(DP), INTENT(IN) :: psic_loc(nrxxs_loc)
  INTEGER :: iir

  !$omp parallel do
  DO iir = 1, nrxxs_loc
    rho_loc(iir) = rho_loc(iir) + &
                   w1_loc*(DBLE(psic_loc(iir))**2 + &
                           AIMAG(psic_loc(iir))**2)
  END DO
  !$omp end parallel do
END SUBROUTINE e_get_rho
! ================================================== !
SUBROUTINE e_calc_rho_r_k(psi_, iks, E_fermi, degauss)
  USE kinds, ONLY: DP
  USE fft_wave, ONLY: wave_g2r
  USE fft_base, ONLY: dffts
  USE wavefunctions, ONLY: psic, psic_nc
  USE klist, ONLY: igk_k, nkstot, xk
  USE wvfct, ONLY: et
  USE scf, ONLY: rho
  USE cell_base, ONLY: omega
  USE lsda_mod, ONLY: current_spin
  USE uspp, ONLY: nkb, okvan, vkb
  USE uspp_init, ONLY: init_us_2
  USE e_wvfct, ONLY: nks, nbnd, npwx, npw, npol, noncolin
  !
  USE wvfct, ONLY: wg_ => wg
  USE klist, ONLY: degauss_ => degauss
  USE klist, ONLY: wk
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
  INTEGER, INTENT(IN) :: iks
  REAL(DP), INTENT(IN)::E_fermi, degauss
  INTEGER::ibnd, ipol, iir
  COMPLEX(DP)::tmp_psi
  REAL(DP), EXTERNAL::wgauss
  REAL(DP)::wg(nbnd)
  !
  IF (nkb > 0) CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
  IF (okvan) CALL sum_bec(iks, current_spin, 1, nbnd, nbnd)
  !
  DO ibnd = 1, nbnd
    wg(ibnd) = wgauss((E_fermi - et(ibnd, iks))*degauss, -99)*wk(iks)/omega
  END DO
  !
  IF (noncolin) THEN
    DO ibnd = 1, nbnd
      CALL wave_g2r(psi_(1:npw, ibnd:ibnd), psic_nc(:, 1), &
                    dffts, igk=igk_k(:, iks))
      CALL wave_g2r(psi_(npwx + 1:npwx + npw, ibnd:ibnd), &
                    psic_nc(:, 2), dffts, igk=igk_k(:, iks))
      !... total
      DO ipol = 1, npol
        CALL e_get_rho(rho%of_r(:, 1), dffts%nnr, wg(ibnd), psic_nc(:, ipol))
      END DO
      !... xyz
      DO iir = 1, dffts%nnr
        rho%of_r(iir, 4) = rho%of_r(iir, 4) + wg(ibnd)* &
                           (DBLE(psic_nc(iir, 1))**2 + AIMAG(psic_nc(iir, 1))**2 &
                            - DBLE(psic_nc(iir, 2))**2 - AIMAG(psic_nc(iir, 2))**2)
      END DO
      CALL zgemm('C', 'N', 1, 1, dffts%nnr, (1.0D0, 0.0D0), &
                 psic_nc(1:dffts%nnr, 1), dffts%nnr, &
                 psic_nc(1:dffts%nnr, 2), dffts%nnr, &
                 (0.0D0, 0.0D0), tmp_psi, 1)
      rho%of_r(iir, 2) = rho%of_r(iir, 2) + wg(ibnd)*2*DBLE(tmp_psi)
      rho%of_r(iir, 3) = rho%of_r(iir, 3) + wg(ibnd)*2*AIMAG(tmp_psi)
    END DO
  ELSE
    DO ibnd = 1, nbnd
      CALL wave_g2r(psi_(1:npw, ibnd:ibnd), psic, dffts, &
                    igk=igk_k(:, iks))
      CALL e_get_rho(rho%of_r(:, current_spin), dffts%nnr, wg(ibnd), psic)
    END DO
  END IF
END SUBROUTINE e_calc_rho_r_k
! ================================================== !
!> calc rho%of_g from rho%of_r \
!> update rho%of_r from rho%of_g
SUBROUTINE e_calc_rho_g()
  USE fft_base, ONLY: dffts, dfftp
  USE fft_rho, ONLY: rho_g2r, rho_r2g
  USE scf, ONLY: rho, rhoz_or_updw
  USE symme, ONLY: sym_rho
  USE uspp, ONLY: okvan
  USE lsda_mod, ONLY: lsda
  USE noncollin_module, ONLY: nspin_mag
  IMPLICIT NONE
  CALL rho_r2g(dffts, rho%of_r, rho%of_g)
  IF (okvan) CALL addusdens(rho%of_g(:, :))
  CALL sym_rho(nspin_mag, rho%of_g)
  CALL rho_g2r(dfftp, rho%of_g, rho%of_r)
  IF (lsda) CALL rhoz_or_updw(rho, 'r_and_g', '->rhoz')
END SUBROUTINE e_calc_rho_g

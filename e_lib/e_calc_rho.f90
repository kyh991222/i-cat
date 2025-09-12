SUBROUTINE e_calc_rho_r_k(psi_, iks, E_fermi, degauss)
  USE kinds, ONLY: DP
  USE fft_wave, ONLY: wave_g2r
  USE fft_base, ONLY: dffts
  USE wavefunctions, ONLY: psic_nc
  USE klist, ONLY: igk_k, nkstot
  USE wvfct, ONLY: et
  USE scf, ONLY: rho
  USE cell_base, ONLY: omega
  USE e_wvfct, ONLY: nks, nbnd, npwx, npw, npol, noncolin
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
  INTEGER, INTENT(IN) :: iks
  REAL(DP), INTENT(IN)::E_fermi, degauss
  INTEGER::ibnd, iir
  COMPLEX(DP)::tmp_psi
  REAL(DP), EXTERNAL::wgauss
  REAL(DP)::wg(nbnd)
  !
  DO ibnd = 1, nbnd
    wg(ibnd) = wgauss((E_fermi - et(ibnd, iks))*degauss, -99)/nkstot/omega
  END DO
  !
  IF (noncolin) THEN
    DO ibnd = 1, nbnd
      CALL wave_g2r(psi_(1:npw, ibnd:ibnd), psic_nc(:, 1), &
                    dffts, igk=igk_k(:, iks))
      CALL wave_g2r(psi_(npwx + 1:npwx + npw, ibnd:ibnd), &
                    psic_nc(:, 2), dffts, igk=igk_k(:, iks))
      DO iir = 1, dffts%nnr
        rho%of_r(iir, 4) = rho%of_r(iir, 4) + wg(ibnd)* &
                           (DBLE(psic_nc(iir, 1))**2 + AIMAG(psic_nc(iir, 1))**2 &
                            - DBLE(psic_nc(iir, 2))**2 - AIMAG(psic_nc(iir, 2))**2)
      END DO
      CALL zgemm('C', 'N', 1, 1, dffts%nnr, (1.0D0, 0.0D0), &
                 psic_nc(1:dffts%nnr, 1), dffts%nnr, &
                 psic_nc(1:dffts%nnr, 2), dffts%nnr, &
                 (0.0D0, 0.0D0), tmp_psi, 1)
      rho%of_r(iir, 1) = rho%of_r(iir, 1) + wg(ibnd)*2*DBLE(tmp_psi)
      rho%of_r(iir, 2) = rho%of_r(iir, 2) + wg(ibnd)*2*AIMAG(tmp_psi)
    END DO
  END IF
END SUBROUTINE e_calc_rho_r_k
! ================================================== !
!> calc rho%of_g from rho%of_r \
!> update rho%of_r from rho%of_g
SUBROUTINE e_calc_rho_g()
  USE fft_base, ONLY: dffts, dfftp
  USE fft_rho, ONLY: rho_g2r, rho_r2g
  USE scf, ONLY: rho
  USE symme, ONLY: sym_rho
  USE noncollin_module, ONLY: nspin_mag
  IMPLICIT NONE
  CALL rho_r2g(dffts, rho%of_r, rho%of_g)
  CALL addusdens(rho%of_g(:, :))
  CALL sym_rho(nspin_mag, rho%of_g)
  CALL rho_g2r(dfftp, rho%of_g, rho%of_r)
END SUBROUTINE e_calc_rho_g

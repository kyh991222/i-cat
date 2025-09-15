PROGRAM i_simple
  USE kinds, ONLY: DP
  USE io_files, ONLY: stdout, ionode
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: inter_pool_comm, inter_bgrp_comm, intra_bgrp_comm
  USE fft_base, ONLY: dfftp
  USE lsda_mod, ONLY: lsda
  USE wvfct, ONLY: et
  USE cell_base, ONLY: omega
  USE scf, ONLY: rho
  USE klist, ONLY: wk, xk
  USE lsda_mod, ONLY: current_spin
  USE e_wvfct, ONLY: nbnd, nks, npw, npwx, npol, evc, lsda, &
                     igk_k, noncolin
  USE i_simple_vars, ONLY: i_simple_init, i_simple_setup, &
                           i_simple_fin, i_simple_end_clock, &
                           lQE, E_fermi, degauss, simple_spin
  USE uspp, ONLY: okvan, nkb, becsum, vkb
  USE uspp_init, ONLY: init_us_2
  USE uspp_param, ONLY: nhm
  USE becmod, ONLY: allocate_bec_type, deallocate_bec_type, &
                    becp
  IMPLICIT NONE
  REAL(DP), EXTERNAL::get_clock
  INTEGER::iks, apol, ibnd, iir
  COMPLEX(DP), ALLOCATABLE::O_psi(:, :) !< (G,n) O_a|c_nk(G)> (O: Operator)
  COMPLEX(DP), ALLOCATABLE::O_mat(:) !< (n,m) <nk|O_a|mk>
  REAL(DP)::wg
  REAL(DP), EXTERNAL::wgauss

  !> init
  CALL e_env("i_simple")
  CALL i_simple_init()
  CALL e_init()
  CALL i_simple_setup()
  FLUSH (stdout)

  !> calc
  ALLOCATE (O_psi(npwx*npol, nbnd))
  ALLOCATE (O_mat(nbnd))
  IF (.NOT. (lsda .OR. noncolin)) &
    CALL errore("i_simple", "Given spinless is not proper for spin.", 1)

  IF (lQE) THEN
    rho%of_r = 0.0_DP
  END IF
  IF (okvan) CALL allocate_bec_type(nkb, nbnd, becp, intra_bgrp_comm)
  IF (nhm > 0) becsum(:, :, :) = 0.D0

  DO iks = 1, nks
    CALL iks_start(iks, 'i_simple')

    IF (nkb > 0) CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
    IF (okvan) CALL sum_bec(iks, current_spin, 1, nbnd, nbnd)
    !
    !... Spin
    IF (lQE) THEN
      CALL e_calc_rho_r_k(evc, iks, E_fermi, degauss)
    ELSE
      DO apol = 1, 3
        IF (lsda .AND. apol /= 3) CYCLE
        CALL i_spsi(evc, O_psi, apol, iks)
        CALL i_observ_diag(evc, O_psi, O_mat)

        DO ibnd = 1, nbnd
          wg = wgauss((E_fermi - et(ibnd, iks))*degauss, -99)*wk(iks)
          simple_spin(apol) = simple_spin(apol) + wg*DBLE(O_mat(ibnd))
        END DO
      END DO
    END IF
  END DO
  CALL print_iks(nks, 'i_simple')

  CALL mp_sum(becsum, inter_pool_comm)
  IF (okvan) CALL deallocate_bec_type(becp)
  IF (lQE) THEN
    CALL mp_sum(rho%of_r, inter_pool_comm)
    CALL e_calc_rho_g()
    IF (lsda) THEN
      DO iir = 1, dfftp%nnr
        simple_spin(3) = simple_spin(3) + rho%of_r(iir, 2)
      END DO
    ELSE IF (noncolin) THEN
      DO iir = 1, dfftp%nnr
        simple_spin(1) = simple_spin(1) + rho%of_r(iir, 2)
        simple_spin(2) = simple_spin(2) + rho%of_r(iir, 3)
        simple_spin(3) = simple_spin(3) + rho%of_r(iir, 4)
      END DO
    END IF
    simple_spin = simple_spin*omega/(dfftp%nr1*dfftp%nr2*dfftp%nr3)
    CALL mp_sum(simple_spin, intra_bgrp_comm)
  ELSE
    CALL mp_sum(simple_spin, inter_pool_comm)
  END IF

  !> end
  CALL i_simple_fin()
  CALL i_fin()
  CALL i_simple_end_clock()
  CALL e_fin("i_simple", __DATE__, __TIME__)
  STOP

9999 FORMAT(5X, "k-points: ", I7, " / ", I7, " (Elapsed: ", F10.1, " secs)")
END PROGRAM i_simple

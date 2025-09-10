MODULE i_berry_vars
  USE kinds, ONLY: DP
  USE i_const, ONLY: inf_real
  IMPLICIT NONE
  PUBLIC
  REAL(DP)::eps = 1.0D-4
  REAL(DP)::eta = 1.0D-12
  !... Berry curvature
  REAL(DP)::E_fermi = inf_real
  !... Anomalous Hall Conductivity
  REAL(DP), PRIVATE::temperature = 0.0_DP !< temperature in K
  REAL(DP)::degauss !< Fermi-Dirac distribution factor
  REAL(DP), PRIVATE::E_min, E_max
  REAL(DP)::Emin_Ry, Emax_Ry
  INTEGER::E_cnt = 0
  LOGICAL::l2D = .FALSE. !< ignore x&y components for 2D system
  INTEGER::spol !< starting direction for 2D system
  !... ordinary
  LOGICAL::lberry = .FALSE.
  REAL(DP), ALLOCATABLE::berry_kc(:, :) !< (c,k) Omega_c(k)
  REAL(DP), ALLOCATABLE::AHC(:, :) !< (c,E) sigma_c(E)
  !... spin
  LOGICAL::lspin = .FALSE.
  REAL(DP), ALLOCATABLE::berryS_kc(:, :, :) !< (alpha,c,k) Omega_c^S,alpha(k)
  REAL(DP), ALLOCATABLE::SHC(:, :, :) !< (alpha,c,E) sigma_c^S,alpha(E)
  !... orbital
  LOGICAL::lorb = .FALSE.
  REAL(DP), ALLOCATABLE::berryL_kc(:, :, :) !< (alpha,c,k) Omega_c^L,alpha(k)
  REAL(DP), ALLOCATABLE::LHC(:, :, :) !< (alpha,c,E) sigma_c^L,alpha(E)
  !... relativistic SLI
  LOGICAL::lSLI = .FALSE.
  REAL(DP), ALLOCATABLE::berryR_kc(:, :, :) !< (alpha,c,k) Omega_c^Lambda,alpha(k)
  REAL(DP), ALLOCATABLE::RHC(:, :, :) !< (alpha,c,E) sigma_c^Lambda,alpha(E)
CONTAINS
  SUBROUTINE i_berry_init()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: prefix_ => prefix, tmp_dir
    USE io_global, ONLY: ionode, ionode_id, qestdin
    USE input_parameters, ONLY: prefix, outdir
    USE read_namelists_module, ONLY: check_namelist_read
    USE i_ppsi, ONLY: lMomentum, lNonlocal
    INTEGER::ios = 0
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    NAMELIST /icat_berry/ prefix, outdir, eta, &!< system
      E_fermi, & !< Berry curvature
      temperature, E_min, E_max, E_cnt, & !< AHC
      l2D, lMomentum, lNonlocal, & !< velocity operator
      lberry, lspin, lorb, lSLI !< etc.
    ! read
    CALL e_open_stdin()
    IF (ionode) READ (qestdin, icat_berry, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'icat_berry')
    CALL e_close_stdin()
    ! bcast
    CALL mp_bcast(prefix, ionode_id, intra_image_comm)
    CALL mp_bcast(outdir, ionode_id, intra_image_comm)
    CALL mp_bcast(eta, ionode_id, intra_image_comm)
    CALL mp_bcast(E_fermi, ionode_id, intra_image_comm)
    CALL mp_bcast(temperature, ionode_id, intra_image_comm)
    CALL mp_bcast(E_min, ionode_id, intra_image_comm)
    CALL mp_bcast(E_max, ionode_id, intra_image_comm)
    CALL mp_bcast(E_cnt, ionode_id, intra_image_comm)
    CALL mp_bcast(l2D, ionode_id, intra_image_comm)
    CALL mp_bcast(lMomentum, ionode_id, intra_image_comm)
    CALL mp_bcast(lNonlocal, ionode_id, intra_image_comm)
    CALL mp_bcast(lberry, ionode_id, intra_image_comm)
    CALL mp_bcast(lspin, ionode_id, intra_image_comm)
    CALL mp_bcast(lorb, ionode_id, intra_image_comm)
    CALL mp_bcast(lSLI, ionode_id, intra_image_comm)

    IF (.NOT. (lberry .OR. lspin .OR. lorb .OR. lSLI)) &
      CALL errore('i_berry_init', &
                  'At least one of lberry, lspin, lorb, lSLI must be .TRUE.', &
                  1)
    IF (.NOT. (lMomentum .OR. lNonlocal)) &
      CALL errore('i_berry_init', &
                  "At least one of lMomentum, lNonlocal must be .TRUE.", &
                  1)

    ! read file
    tmp_dir = trimcheck(outdir)
    prefix_ = TRIM(prefix)
    CALL i_read_file_qe()
  END SUBROUTINE i_berry_init
  !
  SUBROUTINE i_berry_setup()
    USE constants, ONLY: RYTOEV, K_BOLTZMANN_RY
    USE io_global, ONLY: stdout
    USE klist, ONLY: nks
    USE i_ppsi, ONLY: i_ppsi_msg
    IF (l2D) THEN
      WRITE (stdout, '(5X, A)') "2D mode is on."
      spol = 3
    ELSE
      spol = 1
    END IF
    CALL i_ppsi_msg()
    ! convert eV to Ry
    eta = eta/RYTOEV
    IF (E_fermi == inf_real) THEN
      WRITE (stdout, '(5X, A)') "Fermi Energy not given from input."
      WRITE (stdout, '(5X, A)') "Use PW output for Fermi Energy."
      CALL e_Ef(E_fermi)
    ELSE
      WRITE (stdout, '(5X, A)') "Fermi Energy given from input"
      E_fermi = E_fermi/RYTOEV
    END IF
    WRITE (stdout, '(5X, A, F10.4,/)') "Fermi Energy (eV):", E_fermi*RYTOEV
    ! allocation
    IF (E_cnt /= 0) THEN
      CALL errore('i_berry_init', 'E_min is larger than E_max.', E_min >= E_max)
      IF (temperature == 0.0_DP) THEN
        degauss = 1.0D-12 !< small value
      END IF
      degauss = 1.0_DP/(temperature*K_BOLTZMANN_RY)
      Emin_Ry = E_min/RYTOEV + E_fermi
      Emax_Ry = E_max/RYTOEV + E_fermi
    END IF
    IF (lberry) THEN
      ALLOCATE (berry_kc(3, nks))
      berry_kc = 0.0_DP
      ALLOCATE (AHC(3, E_cnt))
      AHC = 0.0_DP
    END IF
    IF (lspin) THEN
      ALLOCATE (berryS_kc(3, 3, nks))
      berryS_kc = 0.0_DP
      ALLOCATE (SHC(3, 3, E_cnt))
      SHC = 0.0_DP
    END IF
    IF (lorb) THEN
      ALLOCATE (berryL_kc(3, 3, nks))
      berryL_kc = 0.0_DP
      ALLOCATE (LHC(3, 3, E_cnt))
      LHC = 0.0_DP
    END IF
    IF (lSLI) THEN
      ALLOCATE (berryR_kc(3, 3, nks))
      berryR_kc = 0.0_DP
      ALLOCATE (RHC(3, 3, E_cnt))
      RHC = 0.0_DP
    END IF
  END SUBROUTINE i_berry_setup
  !
  SUBROUTINE i_berry_fin()
    USE constants, ONLY: BOHR_RADIUS_ANGS, BOHR_RADIUS_SI, BOHR_RADIUS_CM, &
                         ELECTRON_SI, H_PLANCK_SI, tpi
    USE i_const, ONLY: m_inv, e
    USE klist, ONLY: xk, nkstot
    USE cell_base, ONLY: omega, at, alat
    USE e_wvfct, ONLY: nks
    USE noncollin_module, ONLY: noncolin
    REAL(DP)::BC_const, BC_conversion
    REAL(DP)::HC_const, HC_conversion
    REAL(DP)::area_xy !< cell Area for 2D system
    REAL(DP)::conversion_factor
    !
    CALL i_write_klist(203, 'klist.dat')
    !... Ordinary
    IF (lberry) THEN
      BC_const = (m_inv**2) !< v=p/m
      BC_conversion = (BOHR_RADIUS_ANGS**2)
      berry_kc = berry_kc*BC_const*BC_conversion
      CALL i_write_Berry('', berry_kc, 'Angstrom^2')
      IF (E_cnt /= 0) THEN
        IF (l2D) THEN
          !... Chern
          area_xy = alat*alat*ABS(at(1, 1)*at(2, 2) - at(1, 2)*at(2, 1))
          HC_const = BC_const/(area_xy)/nkstot*tpi
          HC_conversion = 1
          AHC = AHC*HC_const*HC_conversion
          CALL i_write_HC('Chern', AHC)
        ELSE
          !... AHC
          HC_const = -(ELECTRON_SI**2)/(H_PLANCK_SI/tpi) & !< (e^2/hbar) in SI
                     *BC_const/omega/nkstot
          HC_conversion = 1.0_DP/BOHR_RADIUS_CM !< (bohr**2)/(bohr**3) = 1/bohr
          AHC = AHC*HC_const*HC_conversion
          CALL i_write_HC('ahc', AHC, 'S/cm')
        END IF
      END IF
      DEALLOCATE (berry_kc)
      DEALLOCATE (AHC)
    END IF

    !... Spin
    IF (lspin) THEN
      BC_const = (m_inv**2)/2 !< v=p/m & s=(hbar/2)sigma
      BC_conversion = (BOHR_RADIUS_ANGS**2)
      berryS_kc = berryS_kc*BC_const*BC_conversion
      IF (noncolin) THEN
        CALL i_write_Berry('Sx_hc', berryS_kc(1, :, :), '(hbar)(Angstrom^2)')
        CALL i_write_Berry('Sy_hc', berryS_kc(2, :, :), '(hbar)(Angstrom^2)')
      END IF
      CALL i_write_Berry('Sz_hc', berryS_kc(3, :, :), '(hbar)(Angstrom^2)')
      IF (E_cnt /= 0) THEN
        HC_const = -(ELECTRON_SI**2)/(H_PLANCK_SI/tpi)/e & !< (e/hbar)
                   *BC_const/omega/nkstot
        HC_conversion = 1.0_DP/BOHR_RADIUS_CM
        SHC = SHC*HC_const*HC_conversion
        IF (noncolin) THEN
          CALL i_write_HC('Sx_', SHC(1, :, :), '(hbar/e)(S/cm)')
          CALL i_write_HC('Sy_', SHC(2, :, :), '(hbar/e)(S/cm)')
        END IF
        CALL i_write_HC('Sz_', SHC(3, :, :), '(hbar/e)(S/cm)')
      END IF
      DEALLOCATE (berryS_kc)
      DEALLOCATE (SHC)
    END IF

    !... Orbital
    ! TODO
    !... relativistic SLI
    ! TODO
  CONTAINS
    SUBROUTINE i_write_Berry(prefix, data_bc, unit)
      USE mp, ONLY: mp_bcast
      USE mp_images, ONLY: intra_image_comm
      USE io_files, ONLY: ionode, ionode_id
      CHARACTER(LEN=*), INTENT(IN)::prefix
      REAL(DP), INTENT(IN)::data_bc(3, nks)
      CHARACTER(LEN=*), INTENT(IN)::unit
      !
      INTEGER::iks, ios
      REAL(DP), ALLOCATABLE::berry_collect(:, :)
      INTEGER, PARAMETER::iuBerry = 204
      CHARACTER(LEN=*), PARAMETER::fnBerry = 'berry.dat'
      !
      ALLOCATE (berry_collect(3, nkstot))
      CALL poolcollect(3, nks, data_bc, nkstot, berry_collect)
      !
      IF (ionode) &
        OPEN (iuBerry, file=prefix//fnBerry, iostat=ios)
      CALL mp_bcast(ios, ionode_id, intra_image_comm)
      CALL errore('i_berry_fin', 'Problem opening '//prefix//fnBerry, ios)
      IF (.NOT. ionode) THEN
        DEALLOCATE (berry_collect)
        RETURN
      END IF
      !
      WRITE (iuBerry, 1997) unit
      WRITE (iuBerry, 1998) "iks", "Omega_x", "Omega_y", "Omega_z "
      DO iks = 1, nkstot
        WRITE (iuBerry, 2000) iks, berry_collect(1:3, iks)
      END DO
      CLOSE (iuBerry)
      DEALLOCATE (berry_collect)
      !
1997  FORMAT("# Unit: ", (A))
1998  FORMAT("#", 4(A13, ","))
2000  FORMAT(1X, I13, 6(1X, E13.6))
    END SUBROUTINE i_write_Berry
    !
    SUBROUTINE i_write_HC(prefix, data_hc, unit)
      USE mp, ONLY: mp_sum, mp_bcast
      USE mp_images, ONLY: intra_image_comm
      USE mp_pools, ONLY: inter_pool_comm
      USE io_files, ONLY: ionode, ionode_id
      CHARACTER(LEN=*), INTENT(IN)::prefix
      REAL(DP), INTENT(INOUT)::data_hc(3, E_cnt)
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL::unit
      !
      INTEGER::ie, ios
      REAL(DP)::energy
      REAL(DP)::HC_val(3)
      INTEGER, PARAMETER::iuHC = 205
      CHARACTER(LEN=*), PARAMETER::fnAHC = '.dat'
      !
      CALL mp_sum(data_hc, inter_pool_comm)
      !
      IF (ionode) &
        OPEN (iuHC, file=prefix//fnAHC, iostat=ios)
      CALL mp_bcast(ios, ionode_id, intra_image_comm)
      CALL errore('i_berry_fin', 'Problem opening '//prefix//fnAHC, ios)
      IF (.NOT. ionode) RETURN
      !
      IF (PRESENT(unit)) &
        WRITE (iuHC, 1997) unit
      IF (l2D) THEN
        WRITE (iuHC, 1998) "E-Ef(eV)", "Chern"
      ELSE
        WRITE (iuHC, 1998) "E-Ef(eV)", "sigma_x", "sigma_y", "sigma_z"
      END IF

      IF (E_cnt == 1) THEN
        energy = E_min
        WRITE (iuHC, 2001) energy, data_hc(spol:3, 1)
      ELSE
        HC_val = 0.0_DP
        DO ie = 1, E_cnt
          HC_val = HC_val + data_hc(spol:3, ie)
          energy = E_min + (E_max - E_min)*(ie - 1)/(E_cnt - 1)
          WRITE (iuHC, 2001) energy, data_hc(spol:3, ie)
        END DO
      END IF
      CLOSE (iuHC)
      !
1997  FORMAT("# Unit: ", (A))
1998  FORMAT("#", 4(A13, ","))
2001  FORMAT(1X, E13.6, 6(1X, E13.6))
    END SUBROUTINE i_write_HC
  END SUBROUTINE i_berry_fin
  SUBROUTINE i_berry_end_clock()
    USE io_global, ONLY: stdout
    WRITE (stdout, '(/5x,"Called by i_ppsi:")')
    CALL print_clock('e_compute_pmat')
    CALL print_clock('compute_ppsi')
    CALL print_clock('commutator_Hx_psi')
  END SUBROUTINE i_berry_end_clock
END MODULE i_berry_vars

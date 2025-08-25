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
  !... ordinaty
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
    USE constants, ONLY: RYTOEV, K_BOLTZMANN_RY
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: prefix_ => prefix, tmp_dir
    USE io_global, ONLY: ionode, ionode_id, qestdin, stdout
    USE input_parameters, ONLY: prefix, outdir
    USE read_namelists_module, ONLY: check_namelist_read
    USE klist, ONLY: nkstot
    USE ener, ONLY: ef
    USE e_wvfct, ONLY: nks
    INTEGER::ios = 0
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    NAMELIST /icat_berry/ prefix, outdir, eta, &!< system
      E_fermi, & !< Berry curvature
      temperature, E_min, E_max, E_cnt, & !< AHC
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
    CALL mp_bcast(lberry, ionode_id, intra_image_comm)
    CALL mp_bcast(lspin, ionode_id, intra_image_comm)
    CALL mp_bcast(lorb, ionode_id, intra_image_comm)
    CALL mp_bcast(lSLI, ionode_id, intra_image_comm)
    CALL errore('i_berry_init', &
                'At least one of lberry, lspin, lorb, lSLI must be .TRUE.', &
                .NOT. (lberry .OR. lspin .OR. lorb .OR. lSLI))
    ! read file
    tmp_dir = trimcheck(outdir)
    prefix_ = TRIM(prefix)
    CALL read_file()
    ! convert eV to Ry
    eta = eta/RYTOEV
    IF (E_fermi == inf_real) THEN
      WRITE (stdout, '(5X, A)') "Fermi Energy not given."
      CALL e_Ef(E_fermi)
    ELSE
      E_fermi = E_fermi/RYTOEV
    END IF
    WRITE (stdout, '(5X, A, F10.4)') "Fermi Energy (eV):", E_fermi*RYTOEV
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
      ALLOCATE (berry_kc(3, nkstot))
      berry_kc = 0.0_DP
      ALLOCATE (AHC(3, E_cnt))
      AHC = 0.0_DP
    END IF
    IF (lspin) THEN
      ALLOCATE (berryS_kc(3, 3, nkstot))
      berryS_kc = 0.0_DP
      ALLOCATE (SHC(3, 3, E_cnt))
      SHC = 0.0_DP
    END IF
    IF (lorb) THEN
      ALLOCATE (berryL_kc(3, 3, nkstot))
      berryL_kc = 0.0_DP
      ALLOCATE (LHC(3, 3, E_cnt))
      LHC = 0.0_DP
    END IF
    IF (lSLI) THEN
      ALLOCATE (berryR_kc(3, 3, nkstot))
      berryR_kc = 0.0_DP
      ALLOCATE (RHC(3, 3, E_cnt))
      RHC = 0.0_DP
    END IF
  END SUBROUTINE i_berry_init
  !
  SUBROUTINE i_berry_fin()
    USE constants, ONLY: BOHR_RADIUS_ANGS, BOHR_RADIUS_SI, BOHR_RADIUS_CM, &
                         ELECTRON_SI, H_PLANCK_SI, e2, tpi
    USE i_const, ONLY: m_inv
    USE klist, ONLY: xk, nkstot
    USE cell_base, ONLY: omega
    USE e_wvfct, ONLY: nks
    INTEGER::iks, ie
    REAL(DP)::energy
    REAL(DP)::BC_const, BC_conversion
    REAL(DP)::HC_const, HC_conversion
    REAL(DP)::AHC_val(3) = 0.0_DP
    REAL(DP)::conversion_factor
    !
    INTEGER::iuBerry = 204
    CHARACTER(LEN=*), PARAMETER::fnBerry = 'berry.dat'
    INTEGER::iuAHC = 205
    CHARACTER(LEN=*), PARAMETER::fnAHC = 'ahc.dat'
    !
1999 FORMAT("#", 7(A13, ","))
2000 FORMAT(1X, I13, 6(1X, E13.6))
2001 FORMAT(1X, E13.6, 6(1X, E13.6))

    !... Ordinary
    IF (lberry) THEN
      BC_const = (m_inv**2)
      BC_conversion = (BOHR_RADIUS_ANGS**2)
      berry_kc = berry_kc*BC_const*BC_conversion
      OPEN (iuBerry, file=fnBerry)
      WRITE (iuBerry, 1999) "iks", "kx", "ky", "kz", "Omega_x", "Omega_y", "Omega_z"
      DO iks = 1, nks
        WRITE (iuBerry, 2000) iks, xk(1:3, iks), berry_kc(1:3, iks)
      END DO
      CLOSE (iuBerry)
      DEALLOCATE (berry_kc)
      !... AHC
      IF (E_cnt /= 0) THEN
        HC_const = -(ELECTRON_SI**2)/(H_PLANCK_SI/tpi) & !< (e^2/hbar) in SI
                   *(m_inv**2)/omega/nkstot
        HC_conversion = 1.0_DP/BOHR_RADIUS_CM !< (bohr**2)/(bohr**3) = 1/bohr
        AHC = AHC*HC_const*HC_conversion
        OPEN (iuAHC, file=fnAHC)
        WRITE (iuAHC, 1999) "E-Ef(eV)", "sigma_x", "y", "z (S/cm)"
        IF (E_cnt == 1) THEN
          energy = E_min
          WRITE (iuAHC, 2001) energy, AHC(1:3, 1)
        ELSE
          DO ie = 1, E_cnt
            AHC_val = AHC_val + AHC(1:3, ie)
            energy = E_min + (E_max - E_min)*(ie - 1)/(E_cnt - 1)
            WRITE (iuAHC, 2001) energy, AHC(1:3, ie)
          END DO
        END IF
        CLOSE (iuAHC)
      END IF
      DEALLOCATE (AHC)
    END IF

    !... Spin
    IF (lspin) THEN

    END IF

    !... Orbital
    ! TODO
    !... relativistic SLI
    ! TODO
  END SUBROUTINE i_berry_fin
END MODULE i_berry_vars

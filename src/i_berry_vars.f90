MODULE i_berry_vars
  USE kinds, ONLY: DP
  USE i_const, ONLY: inf_real
  IMPLICIT NONE
  PUBLIC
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

  LOGICAL::lwrite_bcnk = .FALSE. !< print berry curvature at each k-point and band
  INTEGER, PRIVATE::iubcnk(10) = (/290, 291, 292, 293, 294, 295, 296, 297, 298, 299/)
  INTEGER::apol
  INTEGER::current_berry = 0
  !< for iubcnk factor. \
  !< 1: ordinary, 2: spin, 3: orbital, 4: relativistic SLI
  !... ordinary
  LOGICAL::lberry = .FALSE.
  REAL(DP), ALLOCATABLE::berry_kc(:, :) !< (c,k) Omega_c(k)
  REAL(DP), ALLOCATABLE::AHC(:, :) !< (c,E) sigma_c(E)
  REAL(DP):: berry_factor, AHC_factor
  !... spin
  LOGICAL::lspin = .FALSE.
  REAL(DP), ALLOCATABLE::berryS_kc(:, :, :) !< (alpha,c,k) Omega_c^S,alpha(k)
  REAL(DP), ALLOCATABLE::SHC(:, :, :) !< (alpha,c,E) sigma_c^S,alpha(E)
  REAL(DP):: berryS_factor, SHC_factor
  !... orbital
  LOGICAL::lorb = .FALSE.
  REAL(DP), ALLOCATABLE::berryL_kc(:, :, :) !< (alpha,c,k) Omega_c^L,alpha(k)
  REAL(DP), ALLOCATABLE::LHC(:, :, :) !< (alpha,c,E) sigma_c^L,alpha(E)
  REAL(DP):: berryL_factor, LHC_factor
  !... relativistic SLI
  LOGICAL::lSLI = .FALSE.
  REAL(DP), ALLOCATABLE::berryR_kc(:, :, :) !< (alpha,c,k) Omega_c^Lambda,alpha(k)
  REAL(DP), ALLOCATABLE::RHC(:, :, :) !< (alpha,c,E) sigma_c^Lambda,alpha(E)
  REAL(DP):: berryR_factor, RHC_factor
CONTAINS
  SUBROUTINE i_berry_init()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: prefix_ => prefix, tmp_dir
    USE io_global, ONLY: ionode, ionode_id, qestdin, stdout
    USE input_parameters, ONLY: prefix, outdir
    USE read_namelists_module, ONLY: check_namelist_read
    USE i_ppsi, ONLY: lMomentum, lNonlocal
    INTEGER::ios = 0
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    NAMELIST /icat_berry/ prefix, outdir, eta, &!< system
      E_fermi, & !< Berry curvature
      temperature, E_min, E_max, E_cnt, & !< AHC
      l2D, lMomentum, lNonlocal, & !< velocity operator
      lwrite_bcnk, &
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
    CALL mp_bcast(lwrite_bcnk, ionode_id, intra_image_comm)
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
  ! ================================================== !
  SUBROUTINE i_berry_setup()
    USE constants, ONLY: RYTOEV, K_BOLTZMANN_RY
    USE io_global, ONLY: stdout
    USE constants, ONLY: BOHR_RADIUS_ANGS, BOHR_RADIUS_SI, BOHR_RADIUS_CM, &
                         ELECTRON_SI, H_PLANCK_SI, tpi
    USE klist, ONLY: nks, xk, nkstot
    USE cell_base, ONLY: omega, at, alat
    USE i_const, ONLY: m_inv, e
    USE i_var, ONLY: eps
    USE i_ppsi, ONLY: i_ppsi_msg
    REAL(DP)::BC_const, BC_conversion
    REAL(DP)::HC_const, HC_conversion
    REAL(DP)::area_xy !< cell Area for 2D system
    WRITE (stdout, '(5X, A, D15.6)') "eps: ", eps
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
    !... Ordinary
    IF (lberry) THEN
      ALLOCATE (berry_kc(3, nks))
      berry_kc = 0.0_DP
      BC_const = (m_inv**2) !< v=p/m
      BC_conversion = (BOHR_RADIUS_ANGS**2)
      berry_factor = BC_const*BC_conversion
      CALL i_bcnk_init(1)
      IF (E_cnt /= 0) THEN
        ALLOCATE (AHC(3, E_cnt))
        AHC = 0.0_DP
        IF (l2D) THEN
          area_xy = alat*alat*ABS(at(1, 1)*at(2, 2) - at(1, 2)*at(2, 1))
          HC_const = BC_const/(area_xy)/nkstot*tpi
          HC_conversion = 1
        ELSE
          HC_const = -(ELECTRON_SI**2)/(H_PLANCK_SI/tpi) & !< (e^2/hbar) in SI
                     *BC_const/omega/nkstot
          HC_conversion = 1.0_DP/BOHR_RADIUS_CM !< (bohr**2)/(bohr**3) = 1/bohr
        END IF
        AHC_factor = HC_const*HC_conversion
      END IF
    END IF
    !... Spin
    IF (lspin) THEN
      ALLOCATE (berryS_kc(3, 3, nks))
      berryS_kc = 0.0_DP
      BC_const = (m_inv**2)/2 !< v=p/m & s=(hbar/2)sigma
      BC_conversion = (BOHR_RADIUS_ANGS**2)
      berryS_factor = BC_const*BC_conversion
      CALL i_bcnk_init(2)
      IF (E_cnt /= 0) THEN
        ALLOCATE (SHC(3, 3, E_cnt))
        SHC = 0.0_DP
        HC_const = -(ELECTRON_SI**2)/(H_PLANCK_SI/tpi)/e & !< (e/hbar)
                   *BC_const/omega/nkstot
        HC_conversion = 1.0_DP/BOHR_RADIUS_CM
        SHC_factor = HC_const*HC_conversion
      END IF
    END IF
    !... Orbital
    !important: TODO
    IF (lorb) THEN
      ALLOCATE (berryL_kc(3, 3, nks))
      berryL_kc = 0.0_DP
      BC_const = (m_inv**3) !< v=p/m
      BC_conversion = 1
      berryL_factor = BC_const*BC_conversion
      CALL i_bcnk_init(3)
      ALLOCATE (LHC(3, 3, E_cnt))
      LHC = 0.0_DP
      HC_const = 1
      HC_conversion = 1
      LHC_factor = HC_const*HC_conversion
    END IF
    !... Relativistic SLI
    IF (lSLI) THEN
      ALLOCATE (berryR_kc(3, 3, nks))
      berryR_kc = 0.0_DP
      CALL i_bcnk_init(4)
      ALLOCATE (RHC(3, 3, E_cnt))
      RHC = 0.0_DP
    END IF
  END SUBROUTINE i_berry_setup
  ! ================================================== !
  SUBROUTINE i_berry_fin()
    CALL i_write_klist(203, 'klist.dat')
    !... Ordinary
    IF (lberry) THEN
      berry_kc = berry_kc*berry_factor
      CALL i_write_Berry('', berry_kc, 'Angstrom^2')
      IF (E_cnt /= 0) THEN
        AHC = AHC*AHC_factor
        IF (l2D) THEN !> Chern
          CALL i_write_HC('Chern', AHC)
        ELSE !> AHC
          CALL i_write_HC('ahc', AHC, 'S/cm')
        END IF
        DEALLOCATE (AHC)
      END IF
      DEALLOCATE (berry_kc)
    END IF

    !... Spin
    IF (lspin) THEN
      CALL i_write_Berry_pol(berryS_kc, berryS_factor, 'S', '(hbar)(Angstrom^2)')
      DEALLOCATE (berryS_kc)
      IF (E_cnt /= 0) THEN
        CALL i_write_HC_pol(SHC, SHC_factor, 'S', '(hbar/e)(S/cm)')
        DEALLOCATE (SHC)
      END IF
    END IF

    !... Orbital
    IF (lorb) THEN
      CALL i_write_Berry_pol(berryL_kc, berryL_factor, 'L', '(hbar)(Angstrom^2)')
      DEALLOCATE (berryL_kc)
      IF (E_cnt /= 0) THEN
        CALL i_write_HC_pol(LHC, LHC_factor, 'L', '(hbar/e)(S/cm)')
        DEALLOCATE (LHC)
      END IF
    END IF

    !... relativistic SLI
    ! TODO
  CONTAINS
    SUBROUTINE i_write_Berry_pol(berryO_kc, berryO_factor, prefix, units)
      USE noncollin_module, ONLY: noncolin
      REAL(DP), INTENT(INOUT)::berryO_kc(:, :, :)
      REAL(DP), INTENT(IN)::berryO_factor
      CHARACTER(LEN=*), INTENT(IN)::prefix
      CHARACTER(LEN=*), INTENT(IN)::units
      !
      berryO_kc = berryO_kc*berryO_factor
      IF (noncolin) THEN
        CALL i_write_Berry(prefix//'x_', berryO_kc(1, :, :), units)
        CALL i_write_Berry(prefix//'y_', berryO_kc(2, :, :), units)
      END IF
      CALL i_write_Berry(prefix//'z_', berryO_kc(3, :, :), units)
    END SUBROUTINE i_write_Berry_pol
    !
    SUBROUTINE i_write_HC_pol(AOHC, AOHC_factor, prefix, units)
      USE noncollin_module, ONLY: noncolin
      REAL(DP), INTENT(INOUT)::AOHC(:, :, :)
      REAL(DP), INTENT(IN)::AOHC_factor
      CHARACTER(LEN=*), INTENT(IN)::prefix
      CHARACTER(LEN=*), INTENT(IN)::units
      AOHC = AOHC*AOHC_factor
      IF (noncolin) THEN
        CALL i_write_HC(prefix//'x_', AOHC(1, :, :), units)
        CALL i_write_HC(prefix//'y_', AOHC(2, :, :), units)
      END IF
      CALL i_write_HC(prefix//'z_', AOHC(3, :, :), units)
    END SUBROUTINE i_write_HC_pol
    !
    SUBROUTINE i_write_Berry(prefix, data_bc, units)
      USE mp, ONLY: mp_bcast
      USE mp_images, ONLY: intra_image_comm
      USE io_files, ONLY: ionode, ionode_id
      USE klist, ONLY: nks, nkstot
      CHARACTER(LEN=*), INTENT(IN)::prefix
      REAL(DP), INTENT(IN)::data_bc(3, nks)
      CHARACTER(LEN=*), INTENT(IN)::units
      !
      INTEGER::iks, ios
      REAL(DP), ALLOCATABLE::berry_collect(:, :)
      INTEGER, PARAMETER::iuBerry = 204
      CHARACTER(LEN=*), PARAMETER::fnBerry = 'berry.dat'
      !
      CALL i_bcnk_fin()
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
      WRITE (iuBerry, 1997) units
      WRITE (iuBerry, 1998) "iks", "Omega_x", "Omega_y", "Omega_z "
      DO iks = 1, nkstot
        WRITE (iuBerry, 2000) iks, berry_collect(1:3, iks)
      END DO
      CLOSE (iuBerry)
      DEALLOCATE (berry_collect)
      !
1997  FORMAT("# Unit: ", (A))
1998  FORMAT("#", 9999(A13, ","))
2000  FORMAT(1X, I13, 6(1X, E13.6))
    END SUBROUTINE i_write_Berry
    !
    SUBROUTINE i_write_HC(prefix, data_hc, units)
      USE mp, ONLY: mp_sum, mp_bcast
      USE mp_images, ONLY: intra_image_comm
      USE mp_pools, ONLY: inter_pool_comm
      USE io_files, ONLY: ionode, ionode_id
      CHARACTER(LEN=*), INTENT(IN)::prefix
      REAL(DP), INTENT(INOUT)::data_hc(3, E_cnt)
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL::units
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
      IF (PRESENT(units)) &
        WRITE (iuHC, 1997) units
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
1998  FORMAT("#", 9999(A13, ","))
2001  FORMAT(9(1X, E13.6))
    END SUBROUTINE i_write_HC
  END SUBROUTINE i_berry_fin
  ! ================================================== !
  SUBROUTINE i_bcnk_init(current_berry_)
    USE mp_pools, ONLY: my_pool_id
    INTEGER, INTENT(IN)::current_berry_
    INTEGER::idx, jdx
    CHARACTER(LEN=1)::ccal(3) = (/'S', 'L', 'O'/)
    CHARACTER(LEN=1)::cpol(3) = (/'x', 'y', 'z'/)
    CHARACTER(len=10)::postfix
    IF (.NOT. lwrite_bcnk) RETURN
    current_berry = current_berry_
    IF (current_berry == 1) THEN
      WRITE (postfix, '("_",I0)') my_pool_id
      OPEN (iubcnk(1), file='bcnk_'//TRIM(postfix)//'.dat', &
            status='replace', action='write')
      WRITE (iubcnk(1), 1997) "Angstrom^2"
      WRITE (iubcnk(1), 1998) "ibnd", "iks", "Omega_x", "Omega_y", "Omega_z"
    ELSE
      DO idx = 1, 3
        WRITE (postfix, '("_",A,A,"_",I0)') ccal(current_berry - 1), &
          cpol(idx), my_pool_id
        jdx = (current_berry - 2)*3 + idx + 1
        OPEN (iubcnk(jdx), &
              file='bcnk'//TRIM(postfix)//'.dat', &
              status='replace', action='write')
        WRITE (iubcnk(jdx), 1997) "(hbar)(Angstrom^2)"
        WRITE (iubcnk(jdx), 1998) "ibnd", "iks", "Omega_x", "Omega_y", "Omega_z"
      END DO
    END IF
1997 FORMAT("# Unit: ", (A))
1998 FORMAT("#", 9999(A13, ","))
  END SUBROUTINE i_bcnk_init
  ! ================================================== !
  SUBROUTINE i_bcnk_fin()
    INTEGER::idx
    LOGICAL::ios
    IF (.NOT. lwrite_bcnk) RETURN
    DO idx = 1, 10
      INQUIRE (iubcnk(idx), opened=ios)
      IF (ios) CLOSE (iubcnk(idx))
    END DO
  END SUBROUTINE i_bcnk_fin
  ! ================================================== !
  SUBROUTINE i_bcnk_write(bc_nk, iks, ibnd)
    USE klist, ONLY: nkstot
    REAL(DP), INTENT(IN) :: bc_nk(3)
    INTEGER, INTENT(IN) :: iks, ibnd
    INTEGER::idx, jdx, global_iks
    INTEGER, EXTERNAL :: global_kpoint_index
    !
    global_iks = global_kpoint_index(nkstot, iks)
    IF (.NOT. lwrite_bcnk) RETURN
    !
    jdx = (current_berry - 2)*3 + apol + 1
    SELECT CASE (current_berry)
    CASE (1)
      WRITE (iubcnk(1), 2002) ibnd, global_iks, &
        (bc_nk(idx)*berry_factor, idx=1, 3)
    CASE (2)
      WRITE (iubcnk(jdx), 2002) ibnd, global_iks, &
        (bc_nk(idx)*berryS_factor, idx=1, 3)
    CASE (3)
      WRITE (iubcnk(jdx), 2002) ibnd, global_iks, &
        (bc_nk(idx)*berryL_factor, idx=1, 3)
    CASE (4)
      WRITE (iubcnk(jdx), 2002) ibnd, global_iks, &
        (bc_nk(idx)*berryR_factor, idx=1, 3)
    CASE default
      CALL errore('i_bcnk_write', 'invalid current_bcnk', 1)
    END SELECT
    !
2002 FORMAT(2(1X, I13), 9(1X, E13.6))
  END SUBROUTINE i_bcnk_write
  ! ================================================== !
  SUBROUTINE i_berry_end_clock()
    USE io_global, ONLY: stdout
    WRITE (stdout, '(/5x,"Called by i_ppsi:")')
    CALL print_clock('e_compute_pmat')
    CALL print_clock('compute_ppsi')
    CALL print_clock('commutator_Hx_psi')
  END SUBROUTINE i_berry_end_clock
END MODULE i_berry_vars

! ================================================== !
! Anomalous Hall Conductivity calculation
! Refs
! - AHC: Yao, et al. PRL 92.3 (2004): 037204.
! - SHC: Guo, et al. PRL 100.9 (2008): 096401.
! - LHC: Pezo, et al. Physical Review B 106.10 (2022): 104414.
! ================================================== !
MODULE i_berry_vars
  USE kinds, ONLY: DP
  USE i_const, ONLY: inf_real
  IMPLICIT NONE
  PUBLIC
  !... Anomalous Hall Conductivity
  LOGICAL::lAC = .FALSE. !< calculate acAHC instead of dcAHC
  LOGICAL::l2D = .FALSE. !< ignore x&y components for 2D system
  INTEGER::spol !< starting direction for 2D system

  LOGICAL::lwrite_bcnk = .FALSE. !< print berry curvature at each k-point and band
  INTEGER, PRIVATE::iubcnk(10) = (/290, 291, 292, 293, 294, 295, 296, 297, 298, 299/)
  INTEGER::apol
  INTEGER::current_berry = 0
  !< for iubcnk factor. \
  !< 1: ordinary, 2: spin, 3: orbital, 4: relativistic SLI
  !... "": ordinary / "A": Anomalous
  LOGICAL::lberry = .FALSE.
  REAL(DP), ALLOCATABLE::berry_kc(:, :) !< (c,k) Omega_c(k)
  REAL(DP), ALLOCATABLE::AHC_cE(:, :) !< (c,E) sigma_c(E)
  REAL(DP):: berry_factor, AHC_factor
  !... "S": spin
  LOGICAL::lspin = .FALSE.
  REAL(DP), ALLOCATABLE::SBC_kc(:, :, :) !< (alpha,c,k) Omega_c^S,alpha(k)
  REAL(DP), ALLOCATABLE::SHC_cE(:, :, :) !< (alpha,c,E) sigma_c^S,alpha(E)
  REAL(DP):: SBC_factor, SHC_factor
  !... "L": orbital
  LOGICAL::lorb = .FALSE.
  REAL(DP), ALLOCATABLE::LBC_kc(:, :, :) !< (alpha,c,k) Omega_c^L,alpha(k)
  REAL(DP), ALLOCATABLE::LHC_cE(:, :, :) !< (alpha,c,E) sigma_c^L,alpha(E)
  REAL(DP):: LBC_factor, LHC_factor
  !... "R": relativistic SLI
  LOGICAL::lSLI = .FALSE.
  REAL(DP), ALLOCATABLE::RBC_kc(:, :, :) !< (alpha,c,k) Omega_c^Lambda,alpha(k)
  REAL(DP), ALLOCATABLE::RHC_cE(:, :, :) !< (alpha,c,E) sigma_c^Lambda,alpha(E)
  REAL(DP):: RBC_factor, RHC_factor
CONTAINS
  SUBROUTINE i_berry_init()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_global, ONLY: ionode, ionode_id, qestdin
    USE read_namelists_module, ONLY: check_namelist_read
    USE e_io_input, ONLY: prefix, outdir, &
                          e_open_input, e_close_input, &
                          e_io_bcast, e_read_qe
    USE e_Ef, ONLY: E_fermi, temperature, E_min, E_max, E_cnt
    USE i_var, ONLY: eps_et, i_var_bcast
    USE i_ppsi, ONLY: lMomentum, lNonlocal, lUS, i_ppsi_bcast
    !
    USE control_flags, ONLY: noinv
    USE symm_base, ONLY: invsym, nosym
    INTEGER::ios = 0
    NAMELIST /icat_berry/ prefix, outdir, eps_et, &!< system
      E_fermi, & !< Berry curvature
      temperature, E_min, E_max, E_cnt, & !< AHC
      l2D, lMomentum, lNonlocal, lUS, & !< velocity operator
      lwrite_bcnk, lAC, &
      lberry, lspin, lorb, lSLI !< etc.
    ! read
    CALL e_open_input()
    IF (ionode) READ (qestdin, icat_berry, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'icat_berry')
    CALL e_close_input()
    ! bcast
    CALL e_io_bcast(intra_image_comm)
    CALL i_var_bcast(intra_image_comm)
    CALL mp_bcast(E_fermi, ionode_id, intra_image_comm)
    CALL mp_bcast(temperature, ionode_id, intra_image_comm)
    CALL mp_bcast(E_min, ionode_id, intra_image_comm)
    CALL mp_bcast(E_max, ionode_id, intra_image_comm)
    CALL mp_bcast(E_cnt, ionode_id, intra_image_comm)
    CALL mp_bcast(lAC, ionode_id, intra_image_comm)
    CALL mp_bcast(l2D, ionode_id, intra_image_comm)
    CALL mp_bcast(lwrite_bcnk, ionode_id, intra_image_comm)
    CALL mp_bcast(lberry, ionode_id, intra_image_comm)
    CALL mp_bcast(lspin, ionode_id, intra_image_comm)
    CALL mp_bcast(lorb, ionode_id, intra_image_comm)
    CALL mp_bcast(lSLI, ionode_id, intra_image_comm)

    IF (.NOT. (lberry .OR. lspin .OR. lorb .OR. lSLI)) &
      CALL errore('i_berry_init', &
                  'At least one of lberry, lspin, lorb, lSLI must be .TRUE.', &
                  1)
    CALL i_ppsi_bcast()

    ! read file
    CALL e_read_qe(0)
    ! set symmetry flags
    invsym = .FALSE.
    nosym = .TRUE.
    noinv = .TRUE.
  END SUBROUTINE i_berry_init
  ! ================================================== !
  SUBROUTINE i_berry_setup()
    USE constants, ONLY: BOHR_RADIUS_ANGS, BOHR_RADIUS_SI, BOHR_RADIUS_CM, &
                         RYTOEV, tpi, e2
    USE io_global, ONLY: stdout
    USE klist, ONLY: nks, nkstot
    USE cell_base, ONLY: omega, at, alat
    USE i_const, ONLY: m_inv, e1, hbar, Siemens_Ry2SI
    USE e_Ef, ONLY: E_cnt
    REAL(DP)::BC_const, BC_conversion
    REAL(DP)::HC_const, HC_conversion
    REAL(DP)::area_xy !< cell Area for 2D system
    CALL c_setup()
    IF (l2D) THEN
      WRITE (stdout, '(5X, A)') "2D mode is on."
      spol = 3
    ELSE
      spol = 1
    END IF
    IF (lAC) &
      WRITE (stdout, '(5X, A)') 'acAHC mode is on.'
    ! allocation
    !... Ordinary
    IF (lberry) THEN
      ALLOCATE (berry_kc(3, nks))
      berry_kc = 0.0_DP
      BC_const = -1 !< BC=-(~)
      BC_conversion = (BOHR_RADIUS_ANGS**2)
      berry_factor = BC_const*BC_conversion
      CALL i_bcnk_init(1)
      IF (E_cnt /= 0) THEN
        ALLOCATE (AHC_cE(3, E_cnt))
        AHC_cE = 0.0_DP
        IF (l2D) THEN
          area_xy = alat*alat*ABS(at(1, 1)*at(2, 2) - at(1, 2)*at(2, 1))
          HC_const = BC_const/(area_xy)/nkstot*tpi
          HC_conversion = 1
        ELSE
          HC_const = +(e2/hbar)/omega/nkstot  !< AHC = +(~)
          HC_conversion = 1.0_DP/BOHR_RADIUS_CM & !< (bohr**2)/(bohr**3) = 1/bohr
                          *Siemens_Ry2SI
        END IF
        AHC_factor = HC_const*HC_conversion
      END IF
    END IF
    !... Spin
    IF (lspin) THEN
      ALLOCATE (SBC_kc(3, 3, nks))
      SBC_kc = 0.0_DP
      BC_const = +1 !< SBC=+(~)
      BC_conversion = (BOHR_RADIUS_ANGS**2)
      SBC_factor = BC_const*BC_conversion
      CALL i_bcnk_init(2)
      IF (E_cnt /= 0) THEN
        ALLOCATE (SHC_cE(3, 3, E_cnt))
        SHC_cE = 0.0_DP
        HC_const = -(e1/hbar)/omega/nkstot !< SHC=-(~)
        HC_conversion = 1.0_DP/BOHR_RADIUS_CM &
                        *Siemens_Ry2SI
        SHC_factor = HC_const*HC_conversion
      END IF
    END IF
    !... Orbital
    !important: TODO
    IF (lorb) THEN
      ALLOCATE (LBC_kc(3, 3, nks))
      LBC_kc = 0.0_DP
      BC_const = +1 !< LBC=+(~)
      BC_conversion = (BOHR_RADIUS_ANGS**2)
      LBC_factor = BC_const*BC_conversion
      CALL i_bcnk_init(3)
      ALLOCATE (LHC_cE(3, 3, E_cnt))
      LHC_cE = 0.0_DP
      HC_const = -(e1/hbar)/omega/nkstot !< LHC=-(~)
      HC_conversion = 1.0_DP/BOHR_RADIUS_CM &
                      *Siemens_Ry2SI
      LHC_factor = HC_const*HC_conversion
    END IF
    !... Relativistic SLI
    IF (lSLI) THEN
      ALLOCATE (RBC_kc(3, 3, nks))
      RBC_kc = 0.0_DP
      BC_const = +1 !< RBC=+(~)
      BC_conversion = (BOHR_RADIUS_ANGS**2)
      RBC_factor = BC_const*BC_conversion
      CALL i_bcnk_init(4)
      IF (E_cnt /= 0) THEN
        ALLOCATE (RHC_cE(3, 3, E_cnt))
        RHC_cE = 0.0_DP
        HC_const = -(e1/hbar)/omega/nkstot !< RHC=-(~)
        HC_conversion = 1.0_DP/BOHR_RADIUS_CM &
                        *Siemens_Ry2SI
        RHC_factor = HC_const*HC_conversion
      END IF
    END IF
  END SUBROUTINE i_berry_setup
  ! ================================================== !
  SUBROUTINE i_berry_fin()
    USE e_Ef, ONLY: E_cnt
    CALL start_clock('i_berry_fin')
    CALL i_write_klist(203, 'klist.dat')
    !... Ordinary
    IF (lberry) THEN
      berry_kc = berry_kc*berry_factor
      CALL i_write_Berry('', berry_kc, 'Angstrom^2')
      IF (E_cnt /= 0) THEN
        AHC_cE = AHC_cE*AHC_factor
        IF (l2D) THEN !> Chern
          CALL i_write_HC('Chern', AHC_cE)
        ELSE !> AHC
          CALL i_write_HC('ahc', AHC_cE, 'S/cm')
        END IF
        DEALLOCATE (AHC_cE)
      END IF
      DEALLOCATE (berry_kc)
    END IF

    !... Spin
    IF (lspin) THEN
      CALL i_write_Berry_pol(SBC_kc, SBC_factor, 'S', '(hbar)(Angstrom^2)')
      DEALLOCATE (SBC_kc)
      IF (E_cnt /= 0) THEN
        CALL i_write_HC_pol(SHC_cE, SHC_factor, 'S', '(hbar/e)(S/cm)')
        DEALLOCATE (SHC_cE)
      END IF
    END IF

    !... Orbital
    IF (lorb) THEN
      CALL i_write_Berry_pol(LBC_kc, LBC_factor, 'L', '(hbar)(Angstrom^2)')
      DEALLOCATE (LBC_kc)
      IF (E_cnt /= 0) THEN
        CALL i_write_HC_pol(LHC_cE, LHC_factor, 'L', '(hbar/e)(S/cm)')
        DEALLOCATE (LHC_cE)
      END IF
    END IF

    !... relativistic SLI
    IF (lSLI) THEN
      CALL i_write_Berry_pol(RBC_kc, RBC_factor, 'R', '(hbar)(Angstrom^2)')
      DEALLOCATE (RBC_kc)
      IF (E_cnt /= 0) THEN
        CALL i_write_HC_pol(RHC_cE, RHC_factor, 'R', '(hbar/e)(S/cm)')
        DEALLOCATE (RHC_cE)
      END IF
    END IF

    CALL stop_clock('i_berry_fin')
  CONTAINS
    SUBROUTINE i_write_Berry_pol(OBC_kc, OBC_factor, prefix, units)
      USE noncollin_module, ONLY: noncolin
      REAL(DP), INTENT(INOUT)::OBC_kc(:, :, :)
      REAL(DP), INTENT(IN)::OBC_factor
      CHARACTER(LEN=*), INTENT(IN)::prefix
      CHARACTER(LEN=*), INTENT(IN)::units
      !
      OBC_kc = OBC_kc*OBC_factor
      IF (noncolin) THEN
        CALL i_write_Berry(prefix//'x_', OBC_kc(1, :, :), units)
        CALL i_write_Berry(prefix//'y_', OBC_kc(2, :, :), units)
      END IF
      CALL i_write_Berry(prefix//'z_', OBC_kc(3, :, :), units)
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
        CALL i_write_HC(prefix//'x_hc', AOHC(1, :, :), units)
        CALL i_write_HC(prefix//'y_hc', AOHC(2, :, :), units)
      END IF
      CALL i_write_HC(prefix//'z_hc', AOHC(3, :, :), units)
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
1998  FORMAT("#", *(A13, ","))
2000  FORMAT(1X, I13, 6(1X, ES14.6E3))
    END SUBROUTINE i_write_Berry
    !
    SUBROUTINE i_write_HC(prefix, data_hc, units)
      USE mp, ONLY: mp_sum, mp_bcast
      USE mp_images, ONLY: intra_image_comm
      USE mp_pools, ONLY: inter_pool_comm
      USE io_files, ONLY: ionode, ionode_id
      USE e_Ef, ONLY: E_ie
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

      DO ie = 1, E_cnt
        WRITE (iuHC, 2001) E_ie(ie), data_hc(spol:3, ie)
      END DO
      CLOSE (iuHC)
      !
1997  FORMAT("# Unit: ", (A))
1998  FORMAT("#", *(A13, ","))
2001  FORMAT(9(1X, ES14.6E3))
    END SUBROUTINE i_write_HC
  END SUBROUTINE i_berry_fin
  ! ================================================== !
  SUBROUTINE i_bcnk_init(current_berry_)
    USE mp_pools, ONLY: my_pool_id
    INTEGER, INTENT(IN)::current_berry_
    INTEGER::idx, jdx
    CHARACTER(LEN=1)::ccal(3) = (/'S', 'L', 'R'/)
    CHARACTER(LEN=1)::cpol(3) = (/'x', 'y', 'z'/)
    CHARACTER(len=10)::postfix
    IF (.NOT. lwrite_bcnk) RETURN
    current_berry = current_berry_
    IF (current_berry == 1) THEN
      WRITE (postfix, '("_",I0)') my_pool_id
      OPEN (iubcnk(1), file='bcnk'//TRIM(postfix)//'.dat', &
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
1998 FORMAT("#", *(A13, ","))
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
        (bc_nk(idx)*SBC_factor, idx=1, 3)
    CASE (3)
      WRITE (iubcnk(jdx), 2002) ibnd, global_iks, &
        (bc_nk(idx)*LBC_factor, idx=1, 3)
    CASE (4)
      WRITE (iubcnk(jdx), 2002) ibnd, global_iks, &
        (bc_nk(idx)*RBC_factor, idx=1, 3)
    CASE default
      CALL errore('i_bcnk_write', 'invalid current_bcnk', 1)
    END SELECT
    !
2002 FORMAT(2(1X, I13), 9(1X, ES14.6E3))
  END SUBROUTINE i_bcnk_write
  ! ================================================== !
  SUBROUTINE i_berry_end_clock()
    USE io_global, ONLY: stdout
    USE i_ppsi, ONLY: i_ppsi_print_clock
    CALL i_ppsi_print_clock()
    WRITE (stdout, '(/5X,"Called by i_berry:")')
    CALL print_clock('i_berry_calc')
    CALL print_clock('i_berry_fin')
  END SUBROUTINE i_berry_end_clock
END MODULE i_berry_vars

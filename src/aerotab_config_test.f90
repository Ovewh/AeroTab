PROGRAM aerotab_config_test
   USE shr_kind_mod
   USE aerotab_config
   USE aerotab_refind_utils, ONLY: table_lookup, ni_scale_factor
   USE commondefinitions, ONLY: originalNumberMedianRadius, originalSigma
   IMPLICIT NONE

   INTEGER :: npass = 0, nfail = 0

   WRITE(*,*) '=== AeroTab namelist tests ==='
   CALL test_defaults(npass, nfail)
   CALL test_load_namelist(npass, nfail)
   CALL test_missing_file(npass, nfail)
   CALL test_derived_values(npass, nfail)
   CALL test_mode_size_params(npass, nfail)
   CALL test_ni_scale_factor(npass, nfail)
   CALL test_table_lookup(npass, nfail)

   WRITE(*,*)
   IF (nfail == 0) THEN
      WRITE(*,'(A,I0,A)') 'OK: all ', npass, ' tests passed'
   ELSE
      WRITE(*,'(I0,A,I0,A)') nfail, ' FAILED, ', npass, ' passed'
      STOP 1
   END IF

CONTAINS

   SUBROUTINE assert_int(label, got, expected, np, nf)
      CHARACTER(*), INTENT(IN) :: label
      INTEGER(SHR_KIND_IN), INTENT(IN) :: got, expected
      INTEGER, INTENT(INOUT) :: np, nf
      IF (got == expected) THEN
         WRITE(*,*) '  pass  ', TRIM(label)
         np = np + 1
      ELSE
         WRITE(*,*) '  FAIL  ', TRIM(label), '  got=', got, ' exp=', expected
         nf = nf + 1
      END IF
   END SUBROUTINE assert_int

   SUBROUTINE assert_real(label, got, expected, np, nf)
      CHARACTER(*), INTENT(IN) :: label
      REAL(SHR_KIND_R8), INTENT(IN) :: got, expected
      INTEGER, INTENT(INOUT) :: np, nf
      REAL(SHR_KIND_R8), PARAMETER :: tol = 1.0e-12_SHR_KIND_R8
      IF (ABS(got - expected) <= tol * MAX(ABS(expected), 1.0e-30_SHR_KIND_R8)) THEN
         WRITE(*,*) '  pass  ', TRIM(label)
         np = np + 1
      ELSE
         WRITE(*,*) '  FAIL  ', TRIM(label), '  got=', got, ' exp=', expected
         nf = nf + 1
      END IF
   END SUBROUTINE assert_real

   SUBROUTINE assert_logical(label, got, expected, np, nf)
      CHARACTER(*), INTENT(IN) :: label
      LOGICAL, INTENT(IN) :: got, expected
      INTEGER, INTENT(INOUT) :: np, nf
      IF (got .EQV. expected) THEN
         WRITE(*,*) '  pass  ', TRIM(label)
         np = np + 1
      ELSE
         WRITE(*,*) '  FAIL  ', TRIM(label), '  got=', got, ' exp=', expected
         nf = nf + 1
      END IF
   END SUBROUTINE assert_logical

   ! ---------------------------------------------------------------
   ! Test 1: verify module-level defaults before any namelist read
   ! ---------------------------------------------------------------
   SUBROUTINE test_defaults(np, nf)
      INTEGER, INTENT(INOUT) :: np, nf
      WRITE(*,*) ''
      WRITE(*,*) 'Test: module default values'
      CALL assert_real('cfg_rcoag_so4n',     cfg_rcoag_so4n,     0.025_SHR_KIND_R8,   np, nf)
      CALL assert_real('cfg_rcoag_bcn',      cfg_rcoag_bcn,      0.025_SHR_KIND_R8,   np, nf)
      CALL assert_real('cfg_rcoag_ocn',      cfg_rcoag_ocn,      0.06_SHR_KIND_R8,    np, nf)
      CALL assert_int ('cfg_ismolar',         cfg_ismolar,         2,                   np, nf)
      CALL assert_int ('cfg_ismolarh',        cfg_ismolarh,        3,                   np, nf)
      CALL assert_real('cfg_Nnatk',           cfg_Nnatk,           1.0_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_fcondk',          cfg_fcondk,          1.0_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_fcoagk',          cfg_fcoagk,          1.0_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_faqk',            cfg_faqk,            1.0_SHR_KIND_R8,    np, nf)
      CALL assert_int ('output_opts%iopt',    output_opts%iopt,    1,                   np, nf)
      CALL assert_int ('output_opts%ib',      output_opts%ib,      31,                  np, nf)
      CALL assert_logical('output_opts%light',     output_opts%light,     .FALSE.,      np, nf)
      CALL assert_logical('output_opts%extradiag', output_opts%extradiag, .FALSE.,      np, nf)
      CALL assert_real('bin_params%d',        bin_params%d,        0.1_SHR_KIND_R8,    np, nf)
      CALL assert_int ('bin_params%imax',     bin_params%imax,     44,                  np, nf)
      CALL assert_real('bin_params%rmin',     bin_params%rmin,     0.001_SHR_KIND_R8,  np, nf)
      CALL assert_real('bin_params%rmax',     bin_params%rmax,     20.0_SHR_KIND_R8,   np, nf)
      CALL assert_real('bin_params%rhow',     bin_params%rhow,     1.0e3_SHR_KIND_R8,  np, nf)
      CALL assert_real('bin_params%rhosv',    bin_params%rhosv,    1841.0_SHR_KIND_R8, np, nf)
      CALL assert_real('hygro_params%xa',     hygro_params%xa,     0.507_SHR_KIND_R8,  np, nf)
      CALL assert_real('hygro_params%rhca',   hygro_params%rhca,   0.37_SHR_KIND_R8,   np, nf)
      CALL assert_real('hygro_params%rhda',   hygro_params%rhda,   0.80_SHR_KIND_R8,   np, nf)
      CALL assert_real('hygro_params%xbc',    hygro_params%xbc,    5.0e-7_SHR_KIND_R8, np, nf)
      CALL assert_real('hygro_params%xdst',   hygro_params%xdst,   0.0693_SHR_KIND_R8, np, nf)
      CALL assert_real('hygro_params%xoc',    hygro_params%xoc,    0.14_SHR_KIND_R8,   np, nf)
      CALL assert_int ('nkcomp',              nkcomp,              11,                  np, nf)
      CALL assert_int ('kcomp_list(1)',        kcomp_list(1),        0,                  np, nf)
      CALL assert_int ('kcomp_list(11)',       kcomp_list(11),       10,                 np, nf)
      CALL assert_int ('cfg_irelh1',          cfg_irelh1,           1,                  np, nf)
      CALL assert_int ('cfg_irelh2',          cfg_irelh2,           10,                 np, nf)
      CALL assert_int ('cfg_ifombg2',         cfg_ifombg2,          6,                  np, nf)
      CALL assert_int ('cfg_ictot2',          cfg_ictot2,           6,                  np, nf)
      CALL assert_int ('cfg_ictote2',         cfg_ictote2,          16,                 np, nf)
      CALL assert_int ('cfg_ifac2',           cfg_ifac2,            6,                  np, nf)
      CALL assert_int ('cfg_ifbc2',           cfg_ifbc2,            6,                  np, nf)
      CALL assert_int ('cfg_ifaq2',           cfg_ifaq2,            6,                  np, nf)
      CALL assert_int ('cfg_log_level',       cfg_log_level,        1,                  np, nf)
      ! Spot-check mode size defaults (μm for r, dimensionless for σ)
      CALL assert_real('cfg_number_median_radius(0)',  cfg_number_median_radius(0),  0.0626_SHR_KIND_R8,  np, nf)
      CALL assert_real('cfg_number_median_radius(7)',  cfg_number_median_radius(7),  0.63_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_number_median_radius(10)', cfg_number_median_radius(10), 0.75_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_sigma(0)',                 cfg_sigma(0),                 1.60_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_sigma(7)',                 cfg_sigma(7),                 2.00_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_sigma(8)',                 cfg_sigma(8),                 2.10_SHR_KIND_R8,    np, nf)
      ! MMPPE optics perturbation: sentinel default means "no override"
      CALL assert_real('cfg_rad_bc_ni', cfg_rad_bc_ni, -1.0_SHR_KIND_R8, np, nf)
      CALL assert_real('cfg_rad_oc_ni', cfg_rad_oc_ni, -1.0_SHR_KIND_R8, np, nf)
      CALL assert_real('cfg_rad_du_ni', cfg_rad_du_ni, -1.0_SHR_KIND_R8, np, nf)
   END SUBROUTINE test_defaults

   ! ---------------------------------------------------------------
   ! Test 2: load non-default values from every namelist group
   ! ---------------------------------------------------------------
   SUBROUTINE test_load_namelist(np, nf)
      INTEGER, INTENT(INOUT) :: np, nf
      CHARACTER(LEN=32) :: tmpfile = 'test_load.nml'
      INTEGER :: u, ios

      WRITE(*,*) ''
      WRITE(*,*) 'Test: load modified namelist'

      OPEN(NEWUNIT=u, FILE=TRIM(tmpfile), STATUS='REPLACE', IOSTAT=ios)
      IF (ios /= 0) THEN
         WRITE(*,*) '  SKIP: cannot write temp namelist'
         RETURN
      END IF

      ! Groups must appear in the order aerotab_config_init reads them
      WRITE(u,'(A)') '&coagulation_params'
      WRITE(u,'(A)') ' cfg_rcoag_so4n = 0.050'
      WRITE(u,'(A)') ' cfg_rcoag_bcn  = 0.030'
      WRITE(u,'(A)') ' cfg_rcoag_ocn  = 0.090'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&smolarkiewicz_params'
      WRITE(u,'(A)') ' cfg_ismolar  = 4'
      WRITE(u,'(A)') ' cfg_ismolarh = 5'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&mode_partitioning'
      WRITE(u,'(A)') ' cfg_Nnatk  = 0.5'
      WRITE(u,'(A)') ' cfg_fcondk = 0.6'
      WRITE(u,'(A)') ' cfg_fcoagk = 0.7'
      WRITE(u,'(A)') ' cfg_faqk   = 0.8'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&output_options'
      WRITE(u,'(A)') ' output_opts%iopt      = 0'
      WRITE(u,'(A)') ' output_opts%ib        = 19'
      WRITE(u,'(A)') ' output_opts%light     = .true.'
      WRITE(u,'(A)') ' output_opts%extradiag = .true.'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&bin_parameters'
      WRITE(u,'(A)') ' bin_params%d     = 0.2'
      WRITE(u,'(A)') ' bin_params%rmin  = 0.002'
      WRITE(u,'(A)') ' bin_params%rmax  = 10.0'
      WRITE(u,'(A)') ' bin_params%rhow  = 1000.0'
      WRITE(u,'(A)') ' bin_params%rhosv = 1841.0'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&hygroscopicity_params'
      WRITE(u,'(A)') ' hygro_params%xa   = 0.60'
      WRITE(u,'(A)') ' hygro_params%rhca = 0.40'
      WRITE(u,'(A)') ' hygro_params%rhda = 0.85'
      WRITE(u,'(A)') ' hygro_params%xbc  = 1.0e-6'
      WRITE(u,'(A)') ' hygro_params%xdst = 0.10'
      WRITE(u,'(A)') ' hygro_params%xoc  = 0.20'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&mode_size_params'
      WRITE(u,'(A)') ' cfg_number_median_radius = 0.10, 0.02, 0.03, 0.05, 0.05, 0.08,'
      WRITE(u,'(A)') '                            0.25, 0.70, 0.05, 0.35, 0.80,'
      WRITE(u,'(A)') '                            0.02, 0.03, 0.05, 0.05'
      WRITE(u,'(A)') ' cfg_sigma = 1.70, 1.90, 1.90, 1.90, 1.90, 1.65,'
      WRITE(u,'(A)') '             1.65, 2.10, 2.20, 1.80, 1.70,'
      WRITE(u,'(A)') '             1.90, 1.90, 1.90, 1.90'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&optics_perturbation'
      WRITE(u,'(A)') ' cfg_rad_bc_ni = 0.80'
      WRITE(u,'(A)') ' cfg_rad_oc_ni = 0.010'
      WRITE(u,'(A)') ' cfg_rad_du_ni = 5.0e-3'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&file_paths'
      WRITE(u,'(A)') " input_dir   = 'data/'"
      WRITE(u,'(A)') " output_dir  = 'out/'"
      WRITE(u,'(A)') " runlog_file = 'test.log'"
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&kcomp_selection'
      WRITE(u,'(A)') ' nkcomp = 3'
      WRITE(u,'(A)') ' kcomp_list = 0, 5, 10'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&loop_bounds'
      WRITE(u,'(A)') ' cfg_irelh1=1,  cfg_irelh2=5'
      WRITE(u,'(A)') ' cfg_ifombg1=1, cfg_ifombg2=3'
      WRITE(u,'(A)') ' cfg_ifbcbg1=1, cfg_ifbcbg2=3'
      WRITE(u,'(A)') ' cfg_ictot1=1,  cfg_ictot2=3'
      WRITE(u,'(A)') ' cfg_ictote1=1, cfg_ictote2=8'
      WRITE(u,'(A)') ' cfg_ifac1=1,   cfg_ifac2=3'
      WRITE(u,'(A)') ' cfg_ifbc1=1,   cfg_ifbc2=3'
      WRITE(u,'(A)') ' cfg_ifaq1=1,   cfg_ifaq2=3'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&logging'
      WRITE(u,'(A)') ' cfg_log_level = 2'
      WRITE(u,'(A)') '/'
      CLOSE(u)

      CALL aerotab_config_init(TRIM(tmpfile))

      CALL assert_real('cfg_rcoag_so4n',     cfg_rcoag_so4n,     0.050_SHR_KIND_R8,   np, nf)
      CALL assert_real('cfg_rcoag_bcn',      cfg_rcoag_bcn,      0.030_SHR_KIND_R8,   np, nf)
      CALL assert_real('cfg_rcoag_ocn',      cfg_rcoag_ocn,      0.090_SHR_KIND_R8,   np, nf)
      CALL assert_int ('cfg_ismolar',         cfg_ismolar,         4,                   np, nf)
      CALL assert_int ('cfg_ismolarh',        cfg_ismolarh,        5,                   np, nf)
      CALL assert_real('cfg_Nnatk',           cfg_Nnatk,           0.5_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_fcondk',          cfg_fcondk,          0.6_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_fcoagk',          cfg_fcoagk,          0.7_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_faqk',            cfg_faqk,            0.8_SHR_KIND_R8,    np, nf)
      CALL assert_int ('output_opts%iopt',    output_opts%iopt,    0,                   np, nf)
      CALL assert_int ('output_opts%ib',      output_opts%ib,      19,                  np, nf)
      CALL assert_logical('output_opts%light',     output_opts%light,     .TRUE.,       np, nf)
      CALL assert_logical('output_opts%extradiag', output_opts%extradiag, .TRUE.,       np, nf)
      CALL assert_real('bin_params%d',        bin_params%d,        0.2_SHR_KIND_R8,    np, nf)
      CALL assert_real('bin_params%rmin',     bin_params%rmin,     0.002_SHR_KIND_R8,  np, nf)
      CALL assert_real('bin_params%rmax',     bin_params%rmax,     10.0_SHR_KIND_R8,   np, nf)
      CALL assert_real('hygro_params%xa',     hygro_params%xa,     0.60_SHR_KIND_R8,   np, nf)
      CALL assert_real('hygro_params%rhca',   hygro_params%rhca,   0.40_SHR_KIND_R8,   np, nf)
      CALL assert_real('hygro_params%rhda',   hygro_params%rhda,   0.85_SHR_KIND_R8,   np, nf)
      CALL assert_real('hygro_params%xbc',    hygro_params%xbc,    1.0e-6_SHR_KIND_R8, np, nf)
      CALL assert_real('hygro_params%xdst',   hygro_params%xdst,   0.10_SHR_KIND_R8,   np, nf)
      CALL assert_real('hygro_params%xoc',    hygro_params%xoc,    0.20_SHR_KIND_R8,   np, nf)
      CALL assert_int ('nkcomp',              nkcomp,              3,                   np, nf)
      CALL assert_int ('kcomp_list(1)',        kcomp_list(1),        0,                  np, nf)
      CALL assert_int ('kcomp_list(2)',        kcomp_list(2),        5,                  np, nf)
      CALL assert_int ('kcomp_list(3)',        kcomp_list(3),        10,                 np, nf)
      CALL assert_int ('cfg_irelh2',          cfg_irelh2,           5,                  np, nf)
      CALL assert_int ('cfg_ifombg2',         cfg_ifombg2,          3,                  np, nf)
      CALL assert_int ('cfg_ictote2',         cfg_ictote2,          8,                  np, nf)
      CALL assert_int ('cfg_log_level',       cfg_log_level,        2,                  np, nf)
      CALL assert_real('cfg_number_median_radius(0)',  cfg_number_median_radius(0),  0.10_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_number_median_radius(7)',  cfg_number_median_radius(7),  0.70_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_sigma(0)',                 cfg_sigma(0),                 1.70_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_sigma(7)',                 cfg_sigma(7),                 2.10_SHR_KIND_R8,    np, nf)
      CALL assert_real('cfg_rad_bc_ni',       cfg_rad_bc_ni,       0.80_SHR_KIND_R8,   np, nf)
      CALL assert_real('cfg_rad_oc_ni',       cfg_rad_oc_ni,       0.010_SHR_KIND_R8,  np, nf)
      CALL assert_real('cfg_rad_du_ni',       cfg_rad_du_ni,       5.0e-3_SHR_KIND_R8, np, nf)
      ! verify commondefinitions arrays were updated (stored in metres)
      CALL assert_real('originalNumberMedianRadius(0)', originalNumberMedianRadius(0), 0.10e-6_SHR_KIND_R8, np, nf)
      CALL assert_real('originalNumberMedianRadius(7)', originalNumberMedianRadius(7), 0.70e-6_SHR_KIND_R8, np, nf)
      CALL assert_real('originalSigma(0)',              originalSigma(0),              1.70_SHR_KIND_R8,    np, nf)

      OPEN(NEWUNIT=u, FILE=TRIM(tmpfile), STATUS='OLD')
      CLOSE(u, STATUS='DELETE')
   END SUBROUTINE test_load_namelist

   ! ---------------------------------------------------------------
   ! Test 3: missing file must not abort — INQUIRE path
   ! ---------------------------------------------------------------
   SUBROUTINE test_missing_file(np, nf)
      INTEGER, INTENT(INOUT) :: np, nf
      WRITE(*,*) ''
      WRITE(*,*) 'Test: missing namelist file handled gracefully'
      CALL aerotab_config_init('no_such_file_aerotab_42.nml')
      WRITE(*,*) '  pass  missing file did not abort'
      np = np + 1
   END SUBROUTINE test_missing_file

   ! ---------------------------------------------------------------
   ! Test 4: verify derived values itilp = 1-iopt and imax formula
   !   d=0.05, rmin=0.001, rmax=10 → (log10(10)-log10(0.001))/0.05 = 80 → imax=81
   !   iopt=1 → itilp=0
   ! ---------------------------------------------------------------
   SUBROUTINE test_derived_values(np, nf)
      INTEGER, INTENT(INOUT) :: np, nf
      CHARACTER(LEN=32) :: tmpfile = 'test_derived.nml'
      INTEGER :: u, ios

      WRITE(*,*) ''
      WRITE(*,*) 'Test: derived values after aerotab_config_init'

      OPEN(NEWUNIT=u, FILE=TRIM(tmpfile), STATUS='REPLACE', IOSTAT=ios)
      IF (ios /= 0) THEN
         WRITE(*,*) '  SKIP: cannot write temp namelist'
         RETURN
      END IF

      WRITE(u,'(A)') '&coagulation_params /'
      WRITE(u,'(A)') '&smolarkiewicz_params /'
      WRITE(u,'(A)') '&mode_partitioning /'
      WRITE(u,'(A)') '&output_options'
      WRITE(u,'(A)') ' output_opts%iopt      = 1'
      WRITE(u,'(A)') ' output_opts%ib        = 31'
      WRITE(u,'(A)') ' output_opts%light     = .false.'
      WRITE(u,'(A)') ' output_opts%extradiag = .false.'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&bin_parameters'
      WRITE(u,'(A)') ' bin_params%d     = 0.05'
      WRITE(u,'(A)') ' bin_params%rmin  = 0.001'
      WRITE(u,'(A)') ' bin_params%rmax  = 10.0'
      WRITE(u,'(A)') ' bin_params%rhow  = 1000.0'
      WRITE(u,'(A)') ' bin_params%rhosv = 1841.0'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&hygroscopicity_params /'
      WRITE(u,'(A)') '&file_paths /'
      WRITE(u,'(A)') '&kcomp_selection /'
      WRITE(u,'(A)') '&loop_bounds /'
      WRITE(u,'(A)') '&logging /'
      CLOSE(u)

      CALL aerotab_config_init(TRIM(tmpfile))

      ! iopt=1 → itilp must be 0
      CALL assert_int('itilp = 1 - iopt(1)', output_opts%itilp, 0, np, nf)
      ! d=0.05, rmin=0.001, rmax=10 → (1 - (-3)) / 0.05 = 80 → imax = 81
      CALL assert_int('imax formula (d=0.05,rmin=0.001,rmax=10)', bin_params%imax, 81, np, nf)

      OPEN(NEWUNIT=u, FILE=TRIM(tmpfile), STATUS='OLD')
      CLOSE(u, STATUS='DELETE')
   END SUBROUTINE test_derived_values

   ! ---------------------------------------------------------------
   ! Test 5: &mode_size_params — round-trip and commondefinitions write-through
   ! ---------------------------------------------------------------
   SUBROUTINE test_mode_size_params(np, nf)
      INTEGER, INTENT(INOUT) :: np, nf
      CHARACTER(LEN=32) :: tmpfile = 'test_modesz.nml'
      INTEGER :: u, ios
      INTEGER :: k

      WRITE(*,*) ''
      WRITE(*,*) 'Test: mode_size_params namelist and commondefinitions write-through'

      OPEN(NEWUNIT=u, FILE=TRIM(tmpfile), STATUS='REPLACE', IOSTAT=ios)
      IF (ios /= 0) THEN
         WRITE(*,*) '  SKIP: cannot write temp namelist'
         RETURN
      END IF

      ! Minimal file — only the groups needed for a clean state
      WRITE(u,'(A)') '&coagulation_params /'
      WRITE(u,'(A)') '&smolarkiewicz_params /'
      WRITE(u,'(A)') '&mode_partitioning /'
      WRITE(u,'(A)') '&output_options'
      WRITE(u,'(A)') ' output_opts%iopt=1, output_opts%ib=31,'
      WRITE(u,'(A)') ' output_opts%light=.false., output_opts%extradiag=.false.'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&bin_parameters'
      WRITE(u,'(A)') ' bin_params%d=0.1, bin_params%rmin=0.001, bin_params%rmax=20.0,'
      WRITE(u,'(A)') ' bin_params%rhow=1000.0, bin_params%rhosv=1841.0'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&hygroscopicity_params /'
      ! Set distinctive non-default values for a few modes
      WRITE(u,'(A)') '&mode_size_params'
      WRITE(u,'(A)') ' cfg_number_median_radius(0) = 0.09'
      WRITE(u,'(A)') ' cfg_number_median_radius(5) = 0.10'
      WRITE(u,'(A)') ' cfg_sigma(0) = 1.55'
      WRITE(u,'(A)') ' cfg_sigma(9) = 1.65'
      WRITE(u,'(A)') '/'
      WRITE(u,'(A)') '&optics_perturbation /'
      WRITE(u,'(A)') '&file_paths /'
      WRITE(u,'(A)') '&kcomp_selection /'
      WRITE(u,'(A)') '&loop_bounds /'
      WRITE(u,'(A)') '&logging /'
      CLOSE(u)

      CALL aerotab_config_init(TRIM(tmpfile))

      ! cfg values updated
      CALL assert_real('cfg_number_median_radius(0) set',     cfg_number_median_radius(0), 0.09_SHR_KIND_R8, np, nf)
      CALL assert_real('cfg_number_median_radius(5) set',     cfg_number_median_radius(5), 0.10_SHR_KIND_R8, np, nf)
      CALL assert_real('cfg_sigma(0) set',                    cfg_sigma(0),                1.55_SHR_KIND_R8, np, nf)
      CALL assert_real('cfg_sigma(9) set',                    cfg_sigma(9),                1.65_SHR_KIND_R8, np, nf)

      ! commondefinitions arrays written through in metres
      CALL assert_real('originalNumberMedianRadius(0)', originalNumberMedianRadius(0), 0.09e-6_SHR_KIND_R8, np, nf)
      CALL assert_real('originalNumberMedianRadius(5)', originalNumberMedianRadius(5), 0.10e-6_SHR_KIND_R8, np, nf)
      CALL assert_real('originalSigma(0)',               originalSigma(0),              1.55_SHR_KIND_R8,    np, nf)
      CALL assert_real('originalSigma(9)',               originalSigma(9),              1.65_SHR_KIND_R8,    np, nf)

      ! kcomp 7 was set to 0.70 by test_load_namelist; verify it is not disturbed by this init call
      CALL assert_real('cfg_number_median_radius(7) undisturbed', cfg_number_median_radius(7), 0.70_SHR_KIND_R8, np, nf)
      CALL assert_real('originalNumberMedianRadius(7) undisturbed', originalNumberMedianRadius(7), 0.70e-6_SHR_KIND_R8, np, nf)

      OPEN(NEWUNIT=u, FILE=TRIM(tmpfile), STATUS='OLD')
      CLOSE(u, STATUS='DELETE')
   END SUBROUTINE test_mode_size_params

   ! ---------------------------------------------------------------
   ! Test 6: ni_scale_factor — MMPPE calibration ratio, pure function
   ! ---------------------------------------------------------------
   SUBROUTINE test_ni_scale_factor(np, nf)
      INTEGER, INTENT(INOUT) :: np, nf
      WRITE(*,*) ''
      WRITE(*,*) 'Test: ni_scale_factor'
      CALL assert_real('sentinel (<0) -> scale 1.0', &
         ni_scale_factor(0.79_SHR_KIND_R8, -1.0_SHR_KIND_R8), 1.0_SHR_KIND_R8, np, nf)
      CALL assert_real('target == ref -> scale 1.0', &
         ni_scale_factor(0.79_SHR_KIND_R8, 0.79_SHR_KIND_R8), 1.0_SHR_KIND_R8, np, nf)
      CALL assert_real('target = 2x ref -> scale 2.0', &
         ni_scale_factor(0.5_SHR_KIND_R8, 1.0_SHR_KIND_R8), 2.0_SHR_KIND_R8, np, nf)
   END SUBROUTINE test_ni_scale_factor

   ! ---------------------------------------------------------------
   ! Test 7: table_lookup — bracket-search interpolation against a fixture
   !   Fixture rows: (0.40, 1.50, 1.0e-2), (0.60, 1.60, 2.0e-2)
   !   At lambda=0.50 (midpoint): nr=1.55, ni=0.015, stored as nr - i*ni
   ! ---------------------------------------------------------------
   SUBROUTINE test_table_lookup(np, nf)
      INTEGER, INTENT(INOUT) :: np, nf
      CHARACTER(LEN=32) :: tmpfile = 'test_refind_fixture.inp'
      INTEGER :: u, ios
      COMPLEX :: cval

      WRITE(*,*) ''
      WRITE(*,*) 'Test: table_lookup interpolation'

      OPEN(NEWUNIT=u, FILE=TRIM(tmpfile), STATUS='REPLACE', IOSTAT=ios)
      IF (ios /= 0) THEN
         WRITE(*,*) '  SKIP: cannot write temp fixture'
         RETURN
      END IF
      WRITE(u,'(A)') 'c fixture header line 1'
      WRITE(u,'(A)') 'c fixture header line 2'
      WRITE(u,'(A)') ''
      WRITE(u,'(A)') 'c  lambda    nr      ni'
      WRITE(u,'(A)') ''
      WRITE(u,'(A)') ' 0.40  1.50  1.0e-2'
      WRITE(u,'(A)') ' 0.60  1.60  2.0e-2'
      CLOSE(u)

      cval = table_lookup(TRIM(tmpfile), 0.50_SHR_KIND_R8)
      CALL assert_real('table_lookup nr @0.50', REAL(cval,SHR_KIND_R8),  1.55_SHR_KIND_R8,  np, nf)
      CALL assert_real('table_lookup ni @0.50', AIMAG(cval),            -0.015_SHR_KIND_R8, np, nf)

      OPEN(NEWUNIT=u, FILE=TRIM(tmpfile), STATUS='OLD')
      CLOSE(u, STATUS='DELETE')
   END SUBROUTINE test_table_lookup

END PROGRAM aerotab_config_test

MODULE shr_kind_mod

   !----------------------------------------------------------------------------
   ! precision/kind constants add data public
   !----------------------------------------------------------------------------
   public
   integer,parameter :: SHR_KIND_R8 = selected_real_kind(12) ! 8 byte real
   integer,parameter :: SHR_KIND_R4 = selected_real_kind( 6) ! 4 byte real
   integer,parameter :: SHR_KIND_RN = kind(1.0)              ! native real
   integer,parameter :: SHR_KIND_I8 = selected_int_kind (13) ! 8 byte integer
   integer,parameter :: SHR_KIND_I4 = selected_int_kind ( 6) ! 4 byte integer
   integer,parameter :: SHR_KIND_IN = kind(1)                ! native integer
   integer,parameter :: SHR_KIND_CS = 80                     ! short char
   integer,parameter :: SHR_KIND_CL = 256                    ! long char
   integer,parameter :: SHR_KIND_CX = 512                    ! extra-long char
   integer,parameter :: SHR_KIND_CXX= 4096                   ! extra-extra-long char

   !----------------------------------------------------------------------------
   ! Physical constants
   !----------------------------------------------------------------------------
   real(SHR_KIND_R8), parameter :: SHR_CONST_PI = 3.14159265358979323846_SHR_KIND_R8
   real(SHR_KIND_R8), parameter :: SHR_CONST_E  = 2.71828182845904523536_SHR_KIND_R8
   real(SHR_KIND_R8), parameter :: SHR_CONST_EPS = 1.0e-50_SHR_KIND_R8  ! Small number to avoid division by zero

   !----------------------------------------------------------------------------
   ! Fundamental physical constants
   !----------------------------------------------------------------------------
   real(SHR_KIND_R8), parameter :: SHR_CONST_BOLTZ = 1.381e-23_SHR_KIND_R8  ! Boltzmann constant (J/K)
   real(SHR_KIND_R8), parameter :: SHR_CONST_AMU = 1.6606e-27_SHR_KIND_R8    ! Atomic mass unit (kg)
   real(SHR_KIND_R8), parameter :: SHR_CONST_AVOGADRO = 6.02214076e23_SHR_KIND_R8  ! Avogadro's number (mol^-1)
   real(SHR_KIND_R8), parameter :: SHR_CONST_GAS_R = 8.314462618_SHR_KIND_R8  ! Universal gas constant (J/(mol·K))

   !----------------------------------------------------------------------------
   ! Standard conditions
   !----------------------------------------------------------------------------
   real(SHR_KIND_R8), parameter :: SHR_CONST_T0 = 273.15_SHR_KIND_R8  ! Reference temperature (K)
   real(SHR_KIND_R8), parameter :: SHR_CONST_P0 = 101325.0_SHR_KIND_R8  ! Reference pressure (Pa)

   !----------------------------------------------------------------------------
   ! Air and molecular properties
   !----------------------------------------------------------------------------
   real(SHR_KIND_R8), parameter :: SHR_CONST_MAIR = 28.97_SHR_KIND_R8  ! Molar mass of air (kg/kmol)
   real(SHR_KIND_R8), parameter :: SHR_CONST_MSV = 98.08_SHR_KIND_R8  ! Molar mass of H2SO4 (kg/kmol)
   real(SHR_KIND_R8), parameter :: SHR_CONST_MSOA = 144.0_SHR_KIND_R8  ! Molar mass of SOA (kg/kmol)

   ! Diffusion volumes for molecular diffusion calculations (cm^3/mol)
   real(SHR_KIND_R8), parameter :: SHR_CONST_VADAIR = 19.7_SHR_KIND_R8  ! Diffusion volume of air
   real(SHR_KIND_R8), parameter :: SHR_CONST_VADSULFATE = 51.96_SHR_KIND_R8  ! Diffusion volume of H2SO4
   real(SHR_KIND_R8), parameter :: SHR_CONST_VADSOA = 208.18_SHR_KIND_R8  ! Diffusion volume of SOA

   real(SHR_KIND_R8), parameter :: SHR_CONST_RAIR = 1.73e-10_SHR_KIND_R8  ! Air molecule radius (m)

   !----------------------------------------------------------------------------
   ! Density parameters (kg/m^3)
   !----------------------------------------------------------------------------
   real(SHR_KIND_R8), parameter :: SHR_CONST_RHOW = 1000.0_SHR_KIND_R8  ! Water density
   real(SHR_KIND_R8), parameter :: SHR_CONST_RHOSV = 1840.0_SHR_KIND_R8  ! H2SO4 density
   real(SHR_KIND_R8), parameter :: SHR_CONST_RHOBC = 1800.0_SHR_KIND_R8  ! Black carbon density
   real(SHR_KIND_R8), parameter :: SHR_CONST_RHOOC = 1500.0_SHR_KIND_R8  ! Organic carbon density
   real(SHR_KIND_R8), parameter :: SHR_CONST_RHOS = 1769.0_SHR_KIND_R8  ! Sulfate density

END MODULE shr_kind_mod

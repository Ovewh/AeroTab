# 1 "shr_kind_mod.F90"
# 1 "<built-in>"
# 1 "<command-line>"
# 1 "shr_kind_mod.F90"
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

END MODULE shr_kind_mod

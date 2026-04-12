!
! ZDPLASKIN version 2.0a
! (c) 2008, Sergey Pancheshnyi (pancheshnyi@gmail.com)
!
! BOLSIG+
! (c) 2005, Gerjan Hagelaar (gerjan.hagelaar@laplace.univ-tlse.fr)
!
! http://www.zdplaskin.laplace.univ-tlse.fr/
! This software is provided "as is" without warranty and non-commercial use is freely
! granted provided proper reference is made in publications resulting from its use.
! Use of ZDPlasKin in commerical software requires a license.
!
!-----------------------------------------------------------------------------------------------------------------------------------
!
! Sun Apr 12 23:07:53 2026
!
!-----------------------------------------------------------------------------------------------------------------------------------
!
! ELEMENTS:  E  N  H FE 
!
!-----------------------------------------------------------------------------------------------------------------------------------
!
! MODULE ZDPlasKin
!
!-----------------------------------------------------------------------------------------------------------------------------------
module ZDPlasKin
  use dvode_f90_m, only : vode_opts
  implicit none
  public
!
! config
!
  integer, parameter :: species_max = 45, species_electrons = 1, species_length = 7, reactions_max = 518, reactions_length = 35
  double precision                          :: density(species_max)
  integer                                   :: species_charge(species_max)
  character(species_length)                 :: species_name(species_max)
  character(reactions_length)               :: reaction_sign(reactions_max)
  logical                                   :: lreaction_block(reactions_max)
!
! internal config
!
  double precision, parameter, private      :: vode_atol = 1.00D-10, vode_rtol = 1.00D-05, cfg_rtol = 1.00D-01
  integer, parameter, private               :: vode_neq = species_max + 1
  type (vode_opts), private                 :: vode_options
  integer, private                          :: vode_itask, vode_istate, ifile_unit = 5
  double precision, private                 :: stat_dens(species_max), stat_src(species_max), stat_rrt(reactions_max), stat_time, &
                                               dens_loc(vode_neq,0:3), rrt_loc(reactions_max), tsav = -huge(tsav), &
                                               mach_accur, mach_tiny
  double precision                          :: rrt(reactions_max), mrtm(species_max, reactions_max), ZDPlasKin_cfg(14), &
                                               reaction_scale(reactions_max) = 1.0d0
  logical, private                          :: lZDPlasKin_init = .false., lprint, lstat_accum, ldensity_constant, &
                                               density_constant(species_max), lgas_heating
!
! qtplaskin config
!
  logical, private                          :: lqtplaskin, lqtplaskin_first = .true.
  double precision, parameter, private      :: qtplaskin_atol = 1.00D+00, qtplaskin_rtol_def = 1.00D-02
  double precision, private                 :: qtplaskin_rtol = qtplaskin_rtol_def
  integer,          parameter, private      :: qtplaskin_rates_stride_def = 1
  integer,          private                 :: qtplaskin_rates_stride = qtplaskin_rates_stride_def
  character(32), allocatable                :: qtplaskin_user_names(:)
  double precision, allocatable             :: qtplaskin_user_data(:)
!
! physical constants
!
  double precision, parameter, private      :: eV_to_K = 1.16045052d4, q_elem = 1.60217662d-19, k_B = 1.38064852d-23
!
! bolsig+ config
!
  double precision, parameter, private      :: bolsig_rtol = 1.00D-03, bolsig_rtol_half = 3.16D-02, &
                                               bolsig_field_min = 1.00D-01, bolsig_field_max = 1.00D+03, &
                                               bolsig_eecol_frac_def = 1.00D-05
  double precision, private                 :: bolsig_eecol_frac
  integer, parameter, private               :: bolsig_species_max = 7, bolsig_species_length = 3, bolsig_rates_max = 59 
  character(*), parameter, private          :: bolsigfile = "bolsigdb.dat"
  integer                                   :: bolsig_pointer(bolsig_rates_max) = -1
  integer, private                          :: bolsig_species_index(bolsig_species_max) = -1, bolsig_collisions_max = 0 
  logical, private                          :: lbolsig_ignore_gas_temp, lbolsig_Maxwell_EEDF
  double precision, allocatable             :: bolsig_rates(:)
  character(bolsig_species_length), private :: bolsig_species(bolsig_species_max)
  interface
    subroutine ZDPlasKin_bolsig_Init(a)
      character(*), intent(in) :: a
    end subroutine ZDPlasKin_bolsig_Init
    subroutine ZDPlasKin_bolsig_ReadCollisions(a)
      character(*), intent(in) :: a
    end subroutine ZDPlasKin_bolsig_ReadCollisions
    subroutine ZDPlasKin_bolsig_GetCollisions(i,j)
      integer, intent(out) :: i, j
    end subroutine ZDPlasKin_bolsig_GetCollisions
    subroutine ZDPlasKin_bolsig_GetSpeciesName(a,i)
      integer, intent(in) :: i
      character(*), intent(out) :: a
    end subroutine ZDPlasKin_bolsig_GetSpeciesName
    subroutine ZDPlasKin_bolsig_GetReactionName(a,i)
      integer, intent(in) :: i
      character(*), intent(out) :: a
    end subroutine ZDPlasKin_bolsig_GetReactionName
    subroutine ZDPlasKin_bolsig_SolveBoltzmann(i,a,j,b)
      integer, intent(in) :: i, j
      double precision, intent(in)  :: a(i)
      double precision, intent(out) :: b(j)
    end subroutine ZDPlasKin_bolsig_SolveBoltzmann
    subroutine ZDPlasKin_bolsig_GetEEDF(i,a,b)
      integer, intent(in) :: i
      double precision, intent(out) :: a,b
    end subroutine ZDPlasKin_bolsig_GetEEDF
  end interface
!
! data section
!
  data species_charge(1:species_max) &
  /-1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,-1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0,&
    0, 0, 0/
  data species_name(1:species_max) &
  /"E      ","N      ","N2     ","H      ","H2     ","NH     ","NH2    ","NH3    ","H2(V1) ","H2(V2) ","H2(V3) ","H2(A)  ",&
   "N(2D)  ","N(2P)  ","N2(V1) ","N2(V2) ","N2(V3) ","N2(V4) ","N2(V5) ","N2(V6) ","N2(V7) ","N2(V8) ","N2(A'1)","N2(B3) ",&
   "N2(A3) ","N2(C3) ","H^-    ","H^+    ","H2^+   ","H3^+   ","N^+    ","N2^+   ","N3^+   ","N4^+   ","NH^+   ","NH2^+  ",&
   "NH3^+  ","NH4^+  ","N2H^+  ","NH3FE  ","NH2FE  ","NHFE   ","NFE    ","HFE    ","FE     "/
  data reaction_sign(1:54) &
  /"bolsig:N->N                        ","bolsig:N2->N+N(2D)                 ","bolsig:N->N(2P)                    ",&
   "bolsig:H->H                        ","bolsig:H->H^+                      ","bolsig:H2->H2                      ",&
   "bolsig:H2->H2^+                    ","bolsig:H2->H^+                     ","bolsig:H2->H+H                     ",&
   "bolsig:H2->H+H^-                   ","bolsig:H2->H2(V1)(0.516EV)         ","bolsig:H2->H2(V2)(1EV)             ",&
   "bolsig:H2->H2(V3)(1.5EV)           ","bolsig:H2->H2(B3SIG)(8.9EV)        ","bolsig:H2->H2(B1SIG)(11.3EV)       ",&
   "bolsig:H2->H2(C3PI)(11.75EV)       ","bolsig:H2->H2(A3SIG)(11.8EV)       ","bolsig:H2->H2(C1PI)(12.4EV)        ",&
   "bolsig:H2->H2(G1SIG)(13.86EV)      ","bolsig:H2->H2(D3PI)(14.0EV)        ","bolsig:H2->H2(RYDBERG_SUM)(15.2EV) ",&
   "bolsig:N2->N2                      ","bolsig:N2->N^+                     ","bolsig:N2->N2^+                    ",&
   "bolsig:N2->N+N                     ","bolsig:N2->N2(V1)                  ","bolsig:N2->N2(V1RES)               ",&
   "bolsig:N2->N2(V2)                  ","bolsig:N2->N2(V3)                  ","bolsig:N2->N2(V4)                  ",&
   "bolsig:N2->N2(V5)                  ","bolsig:N2->N2(V6)                  ","bolsig:N2->N2(V7)                  ",&
   "bolsig:N2->N2(V8)                  ","bolsig:N2->N2(A3,V0-4)             ","bolsig:N2->N2(A3,V5-9)             ",&
   "bolsig:N2->N2(A3,V10-)             ","bolsig:N2->N2(B3)                  ","bolsig:N2->N2(W3)                  ",&
   "bolsig:N2->N2(B'3)                 ","bolsig:N2->N2(A'1)                 ","bolsig:N2->N2(A1)                  ",&
   "bolsig:N2->N2(W1)                  ","bolsig:N2->N2(C3)                  ","bolsig:N2->N2(E3)                  ",&
   "bolsig:N2->N2(A''1)                ","E+NH=>E+N+H                        ","bolsig:NH->NH^+                    ",&
   "bolsig:NH->N^+                     ","bolsig:NH2->NH2^+                  ","bolsig:NH2->NH^+                   ",&
   "E+NH2=>E+N+H2                      ","E+NH2=>E+NH+H                      ","bolsig:NH3->NH3                    "/
  data reaction_sign(55:108) &
  /"bolsig:NH3->NH3^+                  ","bolsig:NH3->NH2^++H                ","bolsig:NH3->NH3(E1)(5.72EV)        ",&
   "bolsig:NH3->NH3(E2)(8.65EV)        ","bolsig:NH3->NH^++H2                ","bolsig:NH3->N^++H2+H               ",&
   "bolsig:NH3->NH2+H^+                ","bolsig:NH3->NH+H2^+                ","E+N2^+=>N+N                        ",&
   "E+N2^+=>N+N(2D)                    ","E+N2^+=>N+N(2P)                    ","E+N3^+=>N2+N                       ",&
   "E+N3^+=>N2(A3)+N                   ","E+N3^+=>N2(B3)+N                   ","E+N4^+=>N2+N2                      ",&
   "E+N4^+=>N2+N+N                     ","E+H2^+=>H+H                        ","E+H3^+=>H+H2                       ",&
   "E+H3^+=>3H                         ","E+NH^+=>N+H                        ","E+NH2^+=>NH+H                      ",&
   "E+NH2^+=>N+2H                      ","E+NH3^+=>NH+2H                     ","E+NH3^+=>NH2+H                     ",&
   "E+NH4^+=>NH2+2H                    ","E+NH4^+=>NH3+H                     ","E+NH4^+=>NH2+H2                    ",&
   "E+N2H^+=>N2+H                      ","2E+N^+=>E+N                        ","E+N^++ANY_NEUTRAL=>N+ANY_NEUTRAL   ",&
   "2E+N2^+=>E+N2                      ","E+N2^++ANY_NEUTRAL=>N2+ANY_NEUTRAL ","N^++NH3=>NH+NH2^+                  ",&
   "N^++NH3=>NH3^++N                   ","N^++NH3=>N2H^++H2                  ","N^++H2=>NH^++H                     ",&
   "N2^++N=>N2+N^+                     ","N2^++N2(A3)=>N+N3^+                ","N2^++H2=>N2H^++H                   ",&
   "N2^++NH3=>NH3^++N2                 ","N3^++N=>N2+N2^+                    ","N4^++N=>N2+N2+N^+                  ",&
   "N4^++N2=>N2+N2+N2^+                ","H^++NH3=>H+NH3^+                   ","H^++NH=>NH^++H                     ",&
   "H^++NH2=>NH2^++H                   ","H^++H+ANY_NEUTRAL=>H2^++ANY_NEUTRAL","H^++H2=>H2^++H                     ",&
   "H2^++H=>H^++H2                     ","H2^++H2=>H3^++H                    ","H2^++NH3=>NH3^++H2                 ",&
   "H2^++N2=>H+N2H^+                   ","NH^++H2=>NH2^++H                   ","NH^++H2=>H3^++N                    "/
  data reaction_sign(109:162) &
  /"NH^++NH3=>NH3^++NH                 ","NH^++NH3=>NH4^++N                  ","NH^++N2=>N2H^++N                   ",&
   "NH2^++NH3=>NH2+NH3^+               ","NH2^++NH3=>NH+NH4^+                ","NH2^++H2=>NH3^++H                  ",&
   "NH3^++NH3=>NH2+NH4^+               ","N2H^++NH3=>N2+NH4^+                ","N2+ANY_NEUTRAL=>2N+ANY_NEUTRAL     ",&
   "N2+H=>NH+N                         ","N2+H2=>N2+H+H                      ","N(2D)+ANY_NEUTRAL=>N+ANY_NEUTRAL   ",&
   "N(2D)+N2=>N+N2                     ","N(2D)+H2=>NH+H                     ","N(2D)+NH3=>NH+NH2                  ",&
   "N(2P)+N2=>N+N2                     ","N(2P)+N=>N(2D)+N                   ","N(2P)+H2=>H+NH                     ",&
   "N2(A'1)+H2=>2H+N2                  ","N2(A'1)+N2=>N2(B3)+N2              ","N2(A'1)+H=>H+N2                    ",&
   "N2(A'1)+N=>N2+N                    ","N2(A'1)+N2=>N2+N2                  ","N2(A'1)+N2(A'1)=>E+N2^++N2         ",&
   "N2(A'1)+N2(A'1)=>E+N4^+            ","N2(A'1)+H=>NH+N                    ","N2(A'1)+N2=>N2(C3)+N2              ",&
   "N2(A'1)+N2(A3)=>N4^++E             ","N2(A3)+N=>N2+N                     ","N2(A3)+N=>N(2P)+N2                 ",&
   "N2(A3)+N2=>N2+N2                   ","N2(A3)+N2(A3)=>N2+N2(B3)           ","N2(A3)+N2(A3)=>N2+N2(C3)           ",&
   "N2(A3)+N2(A3)=>N2+N2(A3)           ","N2(A3)+H=>N2+H                     ","N2(A3)+H2=>N2+2H                   ",&
   "N2(A3)+NH3=>N2+NH3                 ","N2(A3)+N2(A'1)=>E+N2^++N2          ","N2(A3)+N2(A'1)=>E+N4^+             ",&
   "N2(A3)+N2(V6)=>N2(B3)+N2           ","N2(A3)+N2(V7)=>N2(B3)+N2(V1)       ","N2(A3)+N2(V8)=>N2(B3)+N2(V2)       ",&
   "N2(A3)+N2(A3)=>N2+N+N              ","N2(A3)+NH3=>N2+NH2+H               ","N2(A3)+H=>NH+N                     ",&
   "N2(B3)+H2=>N2(A3)+H2               ","N2(B3)+N2=>N2+N2                   ","N2(B3)+N2=>N2(A3)+N2               ",&
   "N2(B3)+N2=>N2(A3)+N2(V6)           ","N2(B3)+N2(V1)=>N2(A3)+N2(V7)       ","N2(B3)+N2(V2)=>N2(A3)+N2(V8)       ",&
   "N2(B3)+H=>NH+N                     ","N2(B3)+N=>N2(A'1)+N                ","N2(B3)+N=>N2(A3)+N                 "/
  data reaction_sign(163:216) &
  /"N2(B3)+N2=>N2(C3)+N2               ","N2(B3)+N2(A3)=>N2(C3)+N2           ","N2(C3)+N2=>N2(A'1)+N2              ",&
   "N2(C3)+N=>N2(B3)+N                 ","N2(C3)+N2=>N2(B3)+N2(A3)           ","N2(C3)+N2=>N2+N2                   ",&
   "N2(C3)+N2=>N2(B3)+N2               ","N2(C3)+H=>NH+N                     ","N+NH2=>H+H+N2                      ",&
   "N+NH2=>H2+N2                       ","N+NH=>H+N+N                        ","N+NH=>H+N2                         ",&
   "N+H2(A)=>H+NH                      ","N+H2(V1)=>H+NH                     ","N+H2(V2)=>H+NH                     ",&
   "N+H2(V3)=>H+NH                     ","N+N=>E+N2^+                        ","H+NH=>H2+N                         ",&
   "H+NH2=>H2+NH                       ","H+NH3=>H2+NH2                      ","H2+NH2=>H+NH3                      ",&
   "H2+NH=>H+NH2                       ","H2+H=>H+H+H                        ","H2+N2=>H+H+N2                      ",&
   "H2+H2=>H+H+H2                      ","NH+NH=>N+NH2                       ","NH+NH2=>N+NH3                      ",&
   "NH+NH=>N2+H2                       ","NH+NH=>N2+2H                       ","NH+ANY_NEUTRAL=>H+N+ANY_NEUTRAL    ",&
   "NH2+N=>NH+NH                       ","NH2+NH2=>NH+NH3                    ","NH2+ANY_NEUTRAL=>NH+H+ANY_NEUTRAL  ",&
   "NH2+H2(V1)=>H+NH3                  ","NH2+H2(V2)=>H+NH3                  ","NH2+H2(V3)=>H+NH3                  ",&
   "NH3+NH=>NH2+NH2                    ","NH3+ANY_NEUTRAL=>NH2+H+ANY_NEUTRAL ","NH3+ANY_NEUTRAL=>NH+H2+ANY_NEUTRAL ",&
   "N+N+ANY_NEUTRAL=>N2+ANY_NEUTRAL    ","N+N+N=>N2(A3)+N                    ","N+N+H=>N2(A3)+H                    ",&
   "N+N+N2=>N2(B3)+N2                  ","N+N+H2=>N2(B3)+H2                  ","N+N+N=>N2(B3)+N                    ",&
   "N+N+H=>N2(B3)+H                    ","N+N+H2=>N2+H2                      ","N+N+N2=>N2(A3)+N2                  ",&
   "N+N+H2=>N2(A3)+H2                  ","N+H2+N2=>NH2+N2                    ","N+H2+H2=>NH2+H2                    ",&
   "H+H+H2=>H2+H2                      ","H+H+N2=>H2+N2                      ","H+N+N2=>NH+N2                      "/
  data reaction_sign(217:270) &
  /"H+N+H2=>NH+H2                      ","H+NH+N2=>NH2+N2                    ","H+NH+H2=>NH2+H2                    ",&
   "H+NH2+N2=>NH3+N2                   ","H+NH2+H2=>NH3+H2                   ","NH+H2+N2=>NH3+N2                   ",&
   "NH+H2+H2=>NH3+H2                   ","N2(A3)=>N2                         ","N2(B3)=>N2(A3)                     ",&
   "N2(A'1)=>N2                        ","N2(C3)=>N2(B3)                     ","N(2P)=>N(2D)                       ",&
   "N(2D)=>N                           ","N(2P)=>N                           ","N2^++N2+N=>N3^++N2                 ",&
   "N2^++N2+N2=>N4^++N2                ","N^++N2+N=>N2^++N2                  ","N^++N2+N2=>N3^++N2                 ",&
   "H^-+H2^+=>H+H+H                    ","H^-+H3^+=>H2+H+H                   ","H^-+N2^+=>N2+H                     ",&
   "H^-+N4^+=>N2+N2+H                  ","H^-+N2H^+=>N2+H2                   ","H^-+H=>H2+E                        ",&
   "H^-+H=>H+H+E                       ","H^-+NH3^+=>NH3+H                   ","H^-+NH4^+=>NH3+H+H                 ",&
   "E+H=>H^-                           ","E+H2^+=>H^++H^-                    ","H^-+H^+=>H+H                       ",&
   "H^-+H2^+=>H+H2                     ","H^-+H3^+=>H2+2H                    ","H^-+H2^++N2=>H2+H+N2               ",&
   "H^-+H2^++H2=>H2+H+H2               ","H^-+H2^++N=>H2+H+N                 ","H^-+H2^++H=>H2+H+H                 ",&
   "H^-+H3^++N2=>H2+H2+N2              ","H^-+H3^++H2=>H2+H2+H2              ","H^-+H3^++N=>H2+H2+N                ",&
   "H^-+H3^++H=>H2+H2+H                ","H^-+N2^++N2=>N2+H+N2               ","H^-+N2^++H2=>N2+H+H2               ",&
   "H^-+N2^++N=>N2+H+N                 ","H^-+N2^++H=>N2+H+H                 ","H^-+N4^++N2=>N2+N2+H+N2            ",&
   "H^-+N4^++H2=>N2+N2+H+H2            ","H^-+N4^++N=>N2+N2+H+N              ","H^-+N4^++H=>N2+N2+H+H              ",&
   "H^-+N2H^++N2=>N2+H2+N2             ","H^-+N2H^++H2=>N2+H2+H2             ","H^-+N2H^++N=>N2+H2+N               ",&
   "H^-+N2H^++H=>N2+H2+H               ","N2(V1)+N=>N2+N                     ","N2(V2)+N=>N2(V1)+N                 "/
  data reaction_sign(271:324) &
  /"N2(V3)+N=>N2(V2)+N                 ","N2(V4)+N=>N2(V3)+N                 ","N2(V5)+N=>N2(V4)+N                 ",&
   "N2(V6)+N=>N2(V5)+N                 ","N2(V7)+N=>N2(V6)+N                 ","N2(V8)+N=>N2(V7)+N                 ",&
   "N2(V1)+N2=>N2+N2                   ","N2(V2)+N2=>N2(V1)+N2               ","N2(V3)+N2=>N2(V2)+N2               ",&
   "N2(V4)+N2=>N2(V3)+N2               ","N2(V5)+N2=>N2(V4)+N2               ","N2(V6)+N2=>N2(V5)+N2               ",&
   "N2(V7)+N2=>N2(V6)+N2               ","N2(V8)+N2=>N2(V7)+N2               ","N2(V1)+H2=>N2+H2                   ",&
   "N2(V2)+H2=>N2(V1)+H2               ","N2(V3)+H2=>N2(V2)+H2               ","N2(V4)+H2=>N2(V3)+H2               ",&
   "N2(V5)+H2=>N2(V4)+H2               ","N2(V6)+H2=>N2(V5)+H2               ","N2(V7)+H2=>N2(V6)+H2               ",&
   "N2(V8)+H2=>N2(V7)+H2               ","N2(V1)+H=>N2+H                     ","N2(V2)+H=>N2(V1)+H                 ",&
   "N2(V3)+H=>N2(V2)+H                 ","N2(V4)+H=>N2(V3)+H                 ","N2(V5)+H=>N2(V4)+H                 ",&
   "N2(V6)+H=>N2(V5)+H                 ","N2(V7)+H=>N2(V6)+H                 ","N2(V8)+H=>N2(V7)+H                 ",&
   "H2(V1)+H2=>H2+H2                   ","H2(V2)+H2=>H2(V1)+H2               ","H2(V3)+H2=>H2(V2)+H2               ",&
   "H2(V1)+N2=>H2+N2                   ","H2(V2)+N2=>H2(V1)+N2               ","H2(V3)+N2=>H2(V2)+N2               ",&
   "H2(V1)+H=>H2+H                     ","H2(V2)+H=>H2(V1)+H                 ","H2(V3)+H=>H2(V2)+H                 ",&
   "N2(V1)+N2(V1)=>N2+N2(V2)           ","N2(V1)+N2(V2)=>N2+N2(V3)           ","N2(V1)+N2(V3)=>N2+N2(V4)           ",&
   "N2(V1)+N2(V4)=>N2+N2(V5)           ","N2(V1)+N2(V5)=>N2+N2(V6)           ","N2(V1)+N2(V6)=>N2+N2(V7)           ",&
   "N2(V1)+N2(V7)=>N2+N2(V8)           ","N2(V2)+N2=>N2(V1)+N2(V1)           ","N2(V2)+N2(V2)=>N2(V1)+N2(V3)       ",&
   "N2(V2)+N2(V3)=>N2(V1)+N2(V4)       ","N2(V2)+N2(V4)=>N2(V1)+N2(V5)       ","N2(V2)+N2(V5)=>N2(V1)+N2(V6)       ",&
   "N2(V2)+N2(V6)=>N2(V1)+N2(V7)       ","N2(V2)+N2(V7)=>N2(V1)+N2(V8)       ","N2(V3)+N2=>N2(V2)+N2(V1)           "/
  data reaction_sign(325:378) &
  /"N2(V3)+N2(V1)=>N2(V2)+N2(V2)       ","N2(V3)+N2(V3)=>N2(V2)+N2(V4)       ","N2(V3)+N2(V4)=>N2(V2)+N2(V5)       ",&
   "N2(V3)+N2(V5)=>N2(V2)+N2(V6)       ","N2(V3)+N2(V6)=>N2(V2)+N2(V7)       ","N2(V3)+N2(V7)=>N2(V2)+N2(V8)       ",&
   "N2(V4)+N2=>N2(V3)+N2(V1)           ","N2(V4)+N2(V1)=>N2(V3)+N2(V2)       ","N2(V4)+N2(V2)=>N2(V3)+N2(V3)       ",&
   "N2(V4)+N2(V4)=>N2(V3)+N2(V5)       ","N2(V4)+N2(V5)=>N2(V3)+N2(V6)       ","N2(V4)+N2(V6)=>N2(V3)+N2(V7)       ",&
   "N2(V4)+N2(V7)=>N2(V3)+N2(V8)       ","N2(V5)+N2=>N2(V4)+N2(V1)           ","N2(V5)+N2(V1)=>N2(V4)+N2(V2)       ",&
   "N2(V5)+N2(V2)=>N2(V4)+N2(V3)       ","N2(V5)+N2(V3)=>N2(V4)+N2(V4)       ","N2(V5)+N2(V5)=>N2(V4)+N2(V6)       ",&
   "N2(V5)+N2(V6)=>N2(V4)+N2(V7)       ","N2(V5)+N2(V7)=>N2(V4)+N2(V8)       ","N2(V6)+N2=>N2(V5)+N2(V1)           ",&
   "N2(V6)+N2(V1)=>N2(V5)+N2(V2)       ","N2(V6)+N2(V2)=>N2(V5)+N2(V3)       ","N2(V6)+N2(V3)=>N2(V5)+N2(V4)       ",&
   "N2(V6)+N2(V4)=>N2(V5)+N2(V5)       ","N2(V6)+N2(V6)=>N2(V5)+N2(V7)       ","N2(V6)+N2(V7)=>N2(V5)+N2(V8)       ",&
   "N2(V7)+N2=>N2(V6)+N2(V1)           ","N2(V7)+N2(V1)=>N2(V6)+N2(V2)       ","N2(V7)+N2(V2)=>N2(V6)+N2(V3)       ",&
   "N2(V7)+N2(V3)=>N2(V6)+N2(V4)       ","N2(V7)+N2(V4)=>N2(V6)+N2(V5)       ","N2(V7)+N2(V5)=>N2(V6)+N2(V6)       ",&
   "N2(V7)+N2(V7)=>N2(V6)+N2(V8)       ","N2(V8)+N2=>N2(V7)+N2(V1)           ","N2(V8)+N2(V1)=>N2(V7)+N2(V2)       ",&
   "N2(V8)+N2(V2)=>N2(V7)+N2(V3)       ","N2(V8)+N2(V3)=>N2(V7)+N2(V4)       ","N2(V8)+N2(V4)=>N2(V7)+N2(V5)       ",&
   "N2(V8)+N2(V5)=>N2(V7)+N2(V6)       ","N2(V8)+N2(V6)=>N2(V7)+N2(V7)       ","H2(V1)+H2(V1)=>H2+H2(V2)           ",&
   "H2(V1)+H2(V2)=>H2+H2(V3)           ","H2(V2)+H2=>H2(V1)+H2(V1)           ","H2(V2)+H2(V2)=>H2(V1)+H2(V3)       ",&
   "H2(V3)+H2=>H2(V2)+H2(V1)           ","H2(V3)+H2(V1)=>H2(V2)+H2(V2)       ","H2(V1)+N2=>H2+N2(V1)               ",&
   "H2(V1)+N2(V1)=>H2+N2(V2)           ","H2(V1)+N2(V2)=>H2+N2(V3)           ","H2(V1)+N2(V3)=>H2+N2(V4)           ",&
   "H2(V1)+N2(V4)=>H2+N2(V5)           ","H2(V1)+N2(V5)=>H2+N2(V6)           ","H2(V1)+N2(V6)=>H2+N2(V7)           "/
  data reaction_sign(379:432) &
  /"H2(V1)+N2(V7)=>H2+N2(V8)           ","H2(V2)+N2=>H2(V1)+N2(V1)           ","H2(V2)+N2(V1)=>H2(V1)+N2(V2)       ",&
   "H2(V2)+N2(V2)=>H2(V1)+N2(V3)       ","H2(V2)+N2(V3)=>H2(V1)+N2(V4)       ","H2(V2)+N2(V4)=>H2(V1)+N2(V5)       ",&
   "H2(V2)+N2(V5)=>H2(V1)+N2(V6)       ","H2(V2)+N2(V6)=>H2(V1)+N2(V7)       ","H2(V2)+N2(V7)=>H2(V1)+N2(V8)       ",&
   "H2(V3)+N2=>H2(V2)+N2(V1)           ","H2(V3)+N2(V1)=>H2(V2)+N2(V2)       ","H2(V3)+N2(V2)=>H2(V2)+N2(V3)       ",&
   "H2(V3)+N2(V3)=>H2(V2)+N2(V4)       ","H2(V3)+N2(V4)=>H2(V2)+N2(V5)       ","H2(V3)+N2(V5)=>H2(V2)+N2(V6)       ",&
   "H2(V3)+N2(V6)=>H2(V2)+N2(V7)       ","H2(V3)+N2(V7)=>H2(V2)+N2(V8)       ","H2+N2(V1)=>H2(V1)+N2               ",&
   "H2+N2(V2)=>H2(V1)+N2(V1)           ","H2+N2(V3)=>H2(V1)+N2(V2)           ","H2+N2(V4)=>H2(V1)+N2(V3)           ",&
   "H2+N2(V5)=>H2(V1)+N2(V4)           ","H2+N2(V6)=>H2(V1)+N2(V5)           ","H2+N2(V7)=>H2(V1)+N2(V6)           ",&
   "H2+N2(V8)=>H2(V1)+N2(V7)           ","H2(V1)+N2(V1)=>H2(V2)+N2           ","H2(V1)+N2(V2)=>H2(V2)+N2(V1)       ",&
   "H2(V1)+N2(V3)=>H2(V2)+N2(V2)       ","H2(V1)+N2(V4)=>H2(V2)+N2(V3)       ","H2(V1)+N2(V5)=>H2(V2)+N2(V4)       ",&
   "H2(V1)+N2(V6)=>H2(V2)+N2(V5)       ","H2(V1)+N2(V7)=>H2(V2)+N2(V6)       ","H2(V1)+N2(V8)=>H2(V2)+N2(V7)       ",&
   "H2(V2)+N2(V1)=>H2(V3)+N2           ","H2(V2)+N2(V2)=>H2(V3)+N2(V1)       ","H2(V2)+N2(V3)=>H2(V3)+N2(V2)       ",&
   "H2(V2)+N2(V4)=>H2(V3)+N2(V3)       ","H2(V2)+N2(V5)=>H2(V3)+N2(V4)       ","H2(V2)+N2(V6)=>H2(V3)+N2(V5)       ",&
   "H2(V2)+N2(V7)=>H2(V3)+N2(V6)       ","H2(V2)+N2(V8)=>H2(V3)+N2(V7)       ","H2(V1)+N2=>H2+N2(V2)               ",&
   "H2(V1)+N2(V1)=>H2+N2(V3)           ","H2(V1)+N2(V2)=>H2+N2(V4)           ","H2(V1)+N2(V3)=>H2+N2(V5)           ",&
   "H2(V1)+N2(V4)=>H2+N2(V6)           ","H2(V1)+N2(V5)=>H2+N2(V7)           ","H2(V1)+N2(V6)=>H2+N2(V8)           ",&
   "H2(V2)+N2=>H2(V1)+N2(V2)           ","H2(V2)+N2(V1)=>H2(V1)+N2(V3)       ","H2(V2)+N2(V2)=>H2(V1)+N2(V4)       ",&
   "H2(V2)+N2(V3)=>H2(V1)+N2(V5)       ","H2(V2)+N2(V4)=>H2(V1)+N2(V6)       ","H2(V2)+N2(V5)=>H2(V1)+N2(V7)       "/
  data reaction_sign(433:486) &
  /"H2(V2)+N2(V6)=>H2(V1)+N2(V8)       ","H2(V3)+N2=>H2(V2)+N2(V2)           ","H2(V3)+N2(V1)=>H2(V2)+N2(V3)       ",&
   "H2(V3)+N2(V2)=>H2(V2)+N2(V4)       ","H2(V3)+N2(V3)=>H2(V2)+N2(V5)       ","H2(V3)+N2(V4)=>H2(V2)+N2(V6)       ",&
   "H2(V3)+N2(V5)=>H2(V2)+N2(V7)       ","H2(V3)+N2(V6)=>H2(V2)+N2(V8)       ","H2+N2(V2)=>H2(V1)+N2               ",&
   "H2+N2(V3)=>H2(V1)+N2(V1)           ","H2+N2(V4)=>H2(V1)+N2(V2)           ","H2+N2(V5)=>H2(V1)+N2(V3)           ",&
   "H2+N2(V6)=>H2(V1)+N2(V4)           ","H2+N2(V7)=>H2(V1)+N2(V5)           ","H2+N2(V8)=>H2(V1)+N2(V6)           ",&
   "H2(V1)+N2(V2)=>H2(V2)+N2           ","H2(V1)+N2(V3)=>H2(V2)+N2(V1)       ","H2(V1)+N2(V4)=>H2(V2)+N2(V2)       ",&
   "H2(V1)+N2(V5)=>H2(V2)+N2(V3)       ","H2(V1)+N2(V6)=>H2(V2)+N2(V4)       ","H2(V1)+N2(V7)=>H2(V2)+N2(V5)       ",&
   "H2(V1)+N2(V8)=>H2(V2)+N2(V6)       ","H2(V2)+N2(V2)=>H2(V3)+N2           ","H2(V2)+N2(V3)=>H2(V3)+N2(V1)       ",&
   "H2(V2)+N2(V4)=>H2(V3)+N2(V2)       ","H2(V2)+N2(V5)=>H2(V3)+N2(V3)       ","H2(V2)+N2(V6)=>H2(V3)+N2(V4)       ",&
   "H2(V2)+N2(V7)=>H2(V3)+N2(V5)       ","H2(V2)+N2(V8)=>H2(V3)+N2(V6)       ","N2(A3)=>N2                         ",&
   "N2(A'1)=>N2                        ","N2(B3)=>N2                         ","N2(C3)=>N2                         ",&
   "N2(A3)=>N2(B3)                     ","N2(A'1)=>N2(B3)                    ","N2(B3)=>N2(B3)                     ",&
   "N2(C3)=>N2(B3)                     ","N2(V8)=>N2(V7)                     ","N2(V7)=>N2(V6)                     ",&
   "N2(V6)=>N2(V5)                     ","N2(V5)=>N2(V4)                     ","N2(V4)=>N2(V3)                     ",&
   "N2(V3)=>N2(V2)                     ","N2(V2)=>N2(V1)                     ","N2(V1)=>N2                         ",&
   "H2(V3)=>H2(V2)                     ","H2(V2)=>H2(V1)                     ","H2(V1)=>H2                         ",&
   "H2(A)=>H2                          ","NH3+FE=>NH3FE                      ","NH3FE=>NH3+FE                      ",&
   "NH3FE+FE=>NH2FE+HFE                ","NH2FE+FE=>NHFE+HFE                 ","NHFE+FE=>NFE+HFE                   "/
  data reaction_sign(487:518) &
  /"NFE+NFE=>N2+FE+FE                  ","HFE+HFE=>H2+FE+FE                  ","NH3+FE+FE=>NH2FE+HFE               ",&
   "NH2+FE=>NH2FE                      ","NH+FE=>NHFE                        ","N+FE=>NFE                          ",&
   "H+FE=>HFE                          ","N+NFE=>N2+FE                       ","H+HFE=>H2+FE                       ",&
   "N(2P)+FE=>NFE                      ","N(2D)+FE=>NFE                      ","N(2P)+NFE=>N2+FE                   ",&
   "N(2D)+NFE=>N2+FE                   ","H2(A)+NHFE=>NH3+FE                 ","N2(V1)+FE+FE=>NFE+NFE              ",&
   "N2(V2)+FE+FE=>NFE+NFE              ","N2(V3)+FE+FE=>NFE+NFE              ","N2(V4)+FE+FE=>NFE+NFE              ",&
   "N2(V5)+FE+FE=>NFE+NFE              ","N2(V6)+FE+FE=>NFE+NFE              ","N2(V7)+FE+FE=>NFE+NFE              ",&
   "N2(V8)+FE+FE=>NFE+NFE              ","N2(A3)+FE+FE=>NFE+NFE              ","N2(A'1)+FE+FE=>NFE+NFE             ",&
   "N2(B3)+FE+FE=>NFE+NFE              ","N2(C3)+FE+FE=>NFE+NFE              ","N2+FE+FE=>NFE+NFE                  ",&
   "H2(V1)+FE+FE=>HFE+HFE              ","H2(V2)+FE+FE=>HFE+HFE              ","H2(V3)+FE+FE=>HFE+HFE              ",&
   "H2(A)+FE+FE=>HFE+HFE               ","H2+FE+FE=>HFE+HFE                  "/
  data bolsig_species(1:bolsig_species_max) &
  /"H  ","H2 ","N  ","N2 ","NH ","NH2","NH3"/
contains
!-----------------------------------------------------------------------------------------------------------------------------------
!
! initialization
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_init()
  implicit none
  character(256) :: string
  integer :: i, j, k
  write(*,"(/,A)") "ZDPlasKin (version " // "2.0a" // ") INIT:"
  if( lZDPlasKin_init ) call ZDPlasKin_stop("   ERROR: the ZDPlasKin library has been initialized")
  write(string,*) species_max
  write(*,"(2x,A)")  "species        ... " // trim(adjustl(string))
  write(string,*) reactions_max
  write(*,"(2x,A)")  "reactions      ... " // trim(adjustl(string))
  if(species_max<=0 .or. reactions_max<=0) call ZDPlasKin_stop("   ERROR: wrong preconfig data")
  write(*,"(2x,A,$)") "BOLSIG+ loader ... " // trim(adjustl(bolsigfile)) // " : "
  call ZDPlasKin_bolsig_Init(bolsigfile)
  do i = 1, bolsig_species_max
    call ZDPlasKin_bolsig_ReadCollisions(trim(bolsig_species(i)))
    j = bolsig_collisions_max
    call ZDPlasKin_bolsig_GetCollisions(k,bolsig_collisions_max)
    if(bolsig_collisions_max <= j) then
      write(*,*)
      call ZDPlasKin_stop("ERROR: wrong file or missing data " // &
                        "(" // trim(adjustl(bolsigfile)) // ": <" // trim(bolsig_species(i)) // ">).")
    endif
  enddo
  if(bolsig_species_max /= k) then
    write(*,*)
    call ZDPlasKin_stop("ERROR: internal error in BOLSIG+ loader")
  endif
  write(string,*) bolsig_species_max
  write(*,"(A,$)") trim(adjustl(string)) // " species & "
  write(string,*) bolsig_collisions_max
  write(*,"(A)")   trim(adjustl(string)) // " collisions"
  write(*,"(2x,A,$)") "species  link  ... "
  j = 0
  do i = 1, bolsig_species_max
    j = j + 1
    k = 1
    do while(k<=species_max .and. bolsig_species_index(i)<=0)
      call ZDPlasKin_bolsig_GetSpeciesName(string,i)
      if(trim(species_name(k)) == trim(string)) then
        bolsig_species_index(i) = k
      else
        k = k + 1
      endif
    enddo
    if(bolsig_species_index(i) <= 0) call ZDPlasKin_stop("cannot find species link for <" // trim(string) // ">")
  enddo
  write(string,*) j
  write(*,"(A)") trim(adjustl(string))
  write(*,"(2x,A,$)") "process  link  ... "
  i = 1
  j = 1
  do while(i<=reactions_max .and. j<=bolsig_rates_max)
    if(reaction_sign(i)(1:7) == "bolsig:") then
      k = 1
      do while(k<=bolsig_collisions_max .and. bolsig_pointer(j)<=0)
        call ZDPlasKin_bolsig_GetReactionName(string,k)
        if(trim(string) == trim(reaction_sign(i)(8:))) then
          bolsig_pointer(j) = k
        else
          k = k + 1
        endif
      enddo
      if(bolsig_pointer(j) <= 0) call ZDPlasKin_stop("cannot find processes link for <" // trim(reaction_sign(i)) // ">")
      j = j + 1
    endif
    i = i + 1
  enddo
  if(j <= bolsig_rates_max) then
    call ZDPlasKin_stop("internal error")
  else
    write(string,*) bolsig_rates_max
    write(*,"(A)") trim(adjustl(string))
  endif
  i = 0
  do while((1.0d0+10.0d0**(i-1)) /= 1.0d0)
    i = i - 1
  enddo
  mach_accur = 10.0d0**i
  mach_tiny  = sqrt( tiny(mach_tiny) )
  lZDPlasKin_init = .true.
  call ZDPlasKin_reset()
  write(*,"(A,/)") "ZDPlasKin INIT DONE"
  return
end subroutine ZDPlasKin_init
!-----------------------------------------------------------------------------------------------------------------------------------
!
! timestep integration using implicit solver dvode_f90
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_timestep(time,dtime)
  use dvode_f90_m, only : dvode_f90
  implicit none
  double precision, intent(in)    ::  time
  double precision, intent(inout) :: dtime
  double precision, save :: densav(vode_neq) = 0.0d0, cfgsav(3) = 0.0d0
  double precision :: tout
  if(.not. lZDPlasKin_init) call ZDPlasKin_init()
  if( lqtplaskin .and. lqtplaskin_first ) call ZDPlasKin_write_qtplaskin(time)
  if(time < tsav) vode_istate = 1
  tsav = time
  if(dtime > 0.0d0) then
    vode_itask = 1
    tout = time + dtime
    if(dtime < mach_accur*abs(tout)) &
      call ZDPlasKin_stop("ZDPlasKin ERROR: dtime parameter is too small (subroutine ZDPlasKin_timestep)")
  else
    vode_itask = 2
    tout = ( 1.0d0 + mach_accur ) * time + mach_tiny
  endif
  dens_loc(1:species_max,0) = density(:)
  dens_loc(1:species_max,1) = 0.5d0 * ( density(:) + abs( density(:) ) )
  if(any(dens_loc(1:species_max,1) /= densav(1:species_max))) vode_istate = 1
  densav(1:species_max) = dens_loc(1:species_max,1)
  if(vode_istate /= 1 .and. any( abs(cfgsav(:)-ZDPlasKin_cfg(1:3)) > cfg_rtol*abs(cfgsav(:)+ZDPlasKin_cfg(1:3)) )) vode_istate = 1
  cfgsav(:) = ZDPlasKin_cfg(1:3)
  if( lgas_heating ) then
    if(ZDPlasKin_cfg(1) /= densav(species_max+1)) vode_istate = 1
    densav(species_max+1) = ZDPlasKin_cfg(1)
  endif
  call dvode_f90(ZDPlasKin_fex,vode_neq,densav,tsav,tout,vode_itask,vode_istate,vode_options,j_fcn=ZDPlasKin_jex)
  if(vode_istate < 0) then
    write(*,"(A,1pd11.4)") "Tgas   =", ZDPlasKin_cfg(1)
    write(*,"(A,1pd11.4)") "    EN =", ZDPlasKin_cfg(3)
    write(*,"(A,1pd11.4)") "    Te =", ZDPlasKin_cfg(4)
    call ZDPlasKin_stop("ZDPlasKin ERROR: DVODE solver issued an error (subroutine ZDPlasKin_timestep)")
  endif
  if( lgas_heating ) ZDPlasKin_cfg(1) = densav(species_max+1)
  density(:) = dens_loc(1:species_max,0) - dens_loc(1:species_max,1) + densav(1:species_max)
  if(dtime <= 0.0d0) dtime = tsav - time
  if( lstat_accum ) then
    call ZDPlasKin_get_rates(SOURCE_TERMS=dens_loc(1:species_max,0),REACTION_RATES=rrt_loc)
    stat_dens(:) = stat_dens(:) + dtime * density(:)
    stat_src(:)  = stat_src(:)  + dtime * dens_loc(1:species_max,0)
    stat_rrt(:)  = stat_rrt(:)  + dtime * rrt_loc(:)
    stat_time    = stat_time    + dtime
  endif
  if( lqtplaskin ) call ZDPlasKin_write_qtplaskin(time+dtime)
  return
end subroutine ZDPlasKin_timestep
!-----------------------------------------------------------------------------------------------------------------------------------
!
! timestep integration using explicit Euler method
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_timestep_explicit(time,dtime,rtol_loc,atol_loc,switch_implicit)
  implicit none
  double precision, intent(in) ::  time, rtol_loc, atol_loc
  double precision, intent(inout) :: dtime
  double precision, optional, intent(in) :: switch_implicit
  double precision :: time_loc, time_end, dtime_loc, dtime_max
  logical, save :: lwarn = .true.
  if(.not. lZDPlasKin_init) call ZDPlasKin_init()
  if( lqtplaskin .and. lqtplaskin_first ) call ZDPlasKin_write_qtplaskin(time)
  if(rtol_loc <= 0.0d0) call ZDPlasKin_stop("ZDPlasKin ERROR: rtol_loc must be positive (subroutine ZDPlasKin_timestep_explicit)")
  if(atol_loc <= 0.0d0) call ZDPlasKin_stop("ZDPlasKin ERROR: atol_loc must be positive (subroutine ZDPlasKin_timestep_explicit)")
  tsav     = time
  time_loc = 0.0d0
  time_end = 0.5d0 * ( dtime + abs(dtime) ) + mach_tiny
  do while(time_loc < time_end)
    dens_loc(1:species_max,0) = density(:)
    if( lgas_heating ) dens_loc(species_max+1,0) = ZDPlasKin_cfg(1)
    dens_loc(:,1) = 0.5d0 * ( dens_loc(:,0) + abs( dens_loc(:,0) ) )
    call ZDPlasKin_fex(vode_neq,tsav,dens_loc(:,1),dens_loc(:,2))
    where(dens_loc(:,2) >= 0.0d0)
      dens_loc(:,3) = + dens_loc(:,2) /    ( rtol_loc * dens_loc(:,1) + atol_loc ) 
    elsewhere
      dens_loc(:,3) = - dens_loc(:,2) / min( rtol_loc * dens_loc(:,1) + atol_loc , dens_loc(:,1) + mach_tiny )
    endwhere
    dtime_loc = 1.0d0 / ( maxval( dens_loc(:,3) ) + mach_tiny )
    if(dtime > 0.0d0) then
      dtime_max = dtime - time_loc
      dtime_loc = min( dtime_loc , dtime_max )
      if( present(switch_implicit) ) then
        if(dtime_loc*switch_implicit < dtime_max) then
          if(lprint .and. lwarn) then
            write(*,"(A,/,A,1pd9.2,A)") "ZDPlasKin INFO: low efficiency of Euler method (subroutine ZDPlasKin_timestep_explicit)", &
                        "                ZDPlasKin_timestep subroutine will be used in similar conditions (", switch_implicit, ")"
            lwarn = .false.
          endif
          time_loc = tsav
          density(:) = dens_loc(1:species_max,0)
          if( lgas_heating ) ZDPlasKin_cfg(1) = dens_loc(species_max+1,0)
          call ZDPlasKin_timestep(time_loc,dtime_max)
          return
        endif
      endif
    else
      dtime = dtime_loc
    endif
    time_loc = time_loc + dtime_loc
    tsav     = time     +  time_loc
    density(:) = dens_loc(1:species_max,0) + dtime_loc * dens_loc(1:species_max,2)
    if( lgas_heating ) ZDPlasKin_cfg(1) = dens_loc(species_max+1,0) + dtime_loc * dens_loc(species_max+1,2)
  enddo
  if( lstat_accum ) then
    call ZDPlasKin_get_rates(SOURCE_TERMS=dens_loc(1:species_max,0),REACTION_RATES=rrt_loc)
    stat_dens(:) = stat_dens(:) + dtime * density(:)
    stat_src(:)  = stat_src(:)  + dtime * dens_loc(1:species_max,0)
    stat_rrt(:)  = stat_rrt(:)  + dtime * rrt_loc(:)
    stat_time    = stat_time    + dtime
  endif
  if( lqtplaskin ) call ZDPlasKin_write_qtplaskin(time+dtime)
  return
end subroutine ZDPlasKin_timestep_explicit
!-----------------------------------------------------------------------------------------------------------------------------------
!
! update BOLSIG+ solution and get electron parameters
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_bolsig_rates(lbolsig_force)
  implicit none
  logical, optional, intent(in) :: lbolsig_force
  logical :: lforce
  integer :: i, j, k
  integer, save :: bolsig_points_max
  logical, save :: lfirst = .true., leecol = .true.
  double precision :: error, density_loc, cfg_loc(6+bolsig_species_max)
  double precision, save :: low_density_limit = bolsig_rtol, bolsig_mesh_a, bolsig_mesh_b
  double precision, save, allocatable :: bolsig_cfg(:,:), bolsig_reslt(:,:)
  if( lfirst ) then
    if(.not. lZDPlasKin_init) call ZDPlasKin_init()
    bolsig_mesh_a = 1.0d0 / log( 1.0d0 + bolsig_rtol )
    bolsig_mesh_b = bolsig_mesh_a * log( bolsig_field_min ) - 0.5d0
    bolsig_points_max = int( bolsig_mesh_a * log( bolsig_field_max ) - bolsig_mesh_b )
    allocate(bolsig_rates(bolsig_collisions_max), &
             bolsig_cfg(6+bolsig_species_max,0:bolsig_points_max), &
             bolsig_reslt(10+bolsig_collisions_max,0:bolsig_points_max),stat=i)
    if(i /= 0) call ZDPlasKin_stop("ZDPlasKin ERROR: memory allocation error (subroutine ZDPlasKin_bolsig_rates)")
    bolsig_cfg(:,:) = 0.0d0
    lfirst = .false.
  endif
  if( present(lbolsig_force) ) then
    lforce = lbolsig_force
  else
    lforce = .false.
  endif
  if(ZDPlasKin_cfg(1) <= 0.0d0) &
    call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined GAS_TEMPERATURE (subroutine ZDPlasKin_bolsig_rates)")
  if(.not. lbolsig_Maxwell_EEDF ) then
    if(ZDPlasKin_cfg(2) < 0.0d0) &
      call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined REDUCED_FREQUENCY (subroutine ZDPlasKin_bolsig_rates)")
    if(ZDPlasKin_cfg(3) < 0.0d0) &
      call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined REDUCED_FIELD (subroutine ZDPlasKin_bolsig_rates)")
    ZDPlasKin_cfg(4) = 0.0d0
  else
    if(ZDPlasKin_cfg(4) <= 0.0d0) then
      call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined ELECTRON_TEMPERATURE (subroutine ZDPlasKin_bolsig_rates)")
    elseif(lprint .and. ZDPlasKin_cfg(4) < ZDPlasKin_cfg(1)) then
      write(*,"(A)") "ZDPlasKin INFO: ELECTRON_TEMPERATURE is below GAS_TEMPERATURE (subroutine ZDPlasKin_bolsig_rates)"
    endif
    ZDPlasKin_cfg(2:3) = 0.0d0
  endif
  density_loc = 0.5d0 * ( sum(density(bolsig_species_index(:))) + sum(abs(density(bolsig_species_index(:)))) )
  if(density_loc <= mach_tiny) then
    call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined densities configured for BOLSIG+ solver " // &
                                                                     "(subroutine ZDPlasKin_bolsig_rates)")
  elseif( lprint ) then
    call ZDPlasKin_get_density_total(ALL_NEUTRAL=error)
    error = abs( 1.0d0 - density_loc / error )
    if(error > low_density_limit) then
      write(*,"(A,1pd9.2)") "ZDPlasKin INFO: the density of species not configured for BOLSIG+ solver exceeds", error
      low_density_limit = sqrt( low_density_limit )
    endif
  endif
  cfg_loc(1:4) = ZDPlasKin_cfg(1:4)
  cfg_loc(2)   = cfg_loc(2) * 1.0d-6
  cfg_loc(6)   = 0.5d0 * ( density(species_electrons) + abs(density(species_electrons)) )
  cfg_loc(5)   = cfg_loc(6) * 1.0d6
  cfg_loc(6)   = cfg_loc(6) / density_loc
  if(cfg_loc(6) < bolsig_eecol_frac) then
    cfg_loc(6) = 0.0d0
  elseif(lprint .and. leecol) then
    write(*,"(A)") "ZDPlasKin INFO: set electron-electron collisions ON ..."
    leecol = .false.
  endif
  cfg_loc(7:) = 0.5d0 * ( density(bolsig_species_index(:)) + abs(density(bolsig_species_index(:))) ) / density_loc
  if(lbolsig_Maxwell_EEDF .or. bolsig_points_max==0) then
    lforce = .true.
    i = 0
  else
    error = min( max( cfg_loc(3) , bolsig_field_min ) , bolsig_field_max )
    i = int( bolsig_mesh_a * log( error ) - bolsig_mesh_b )
    i = max(0,min(i,bolsig_points_max))
  endif
  if( lforce ) then
    error = 2.0d0
  else
    if(lbolsig_ignore_gas_temp .and. bolsig_cfg(1,i)>0.0d0) then
      cfg_loc(1) = bolsig_cfg(1,i)
      error = 0.0d0
    else
      error = abs( ( cfg_loc(1) - bolsig_cfg(1,i) ) / ( 0.5d0 * ( cfg_loc(1) + bolsig_cfg(1,i) ) + mach_tiny) ) / bolsig_rtol_half
    endif
    if(error <= 1.0d0) then
      error = abs( ( cfg_loc(2) - bolsig_cfg(2,i) ) / ( 0.5d0 * ( cfg_loc(2) + bolsig_cfg(2,i) ) + mach_tiny) ) / bolsig_rtol_half
      if(error <= 1.0d0) then
        error = abs( ( cfg_loc(3) - bolsig_cfg(3,i) ) / ( 0.5d0 * ( cfg_loc(3) + bolsig_cfg(3,i) ) + mach_tiny) ) / bolsig_rtol
        if(error <= 1.0d0) then
          error = abs( ( max(cfg_loc(6),bolsig_eecol_frac) - max(bolsig_cfg(6,i),bolsig_eecol_frac) ) &
           / ( 0.5d0 * ( max(cfg_loc(6),bolsig_eecol_frac) + max(bolsig_cfg(6,i),bolsig_eecol_frac) ) + mach_tiny) ) &
           / bolsig_rtol_half
          if(error <= 1.0d0) error = maxval( abs( cfg_loc(7:) - bolsig_cfg(7:,i) ) ) &
                                     / ( 0.5d0 * maxval( cfg_loc(7:) + bolsig_cfg(7:,i) ) ) / bolsig_rtol
        endif
      endif
    endif
  endif
  if(error > 1.0d0) then
    j = 6 + bolsig_species_max
    k = 10 + bolsig_collisions_max
    bolsig_cfg(:,i) = cfg_loc(:)
    call ZDPlasKin_bolsig_SolveBoltzmann(j,bolsig_cfg(1:j,i),k,bolsig_reslt(1:k,i))
    if(.not. lbolsig_Maxwell_EEDF) then
      bolsig_reslt(2,i) = bolsig_reslt(2, i) * eV_to_K / 1.5d0
    else
      bolsig_reslt(2,i) = cfg_loc(4)
    endif
    bolsig_reslt(3, i) = bolsig_reslt(3, i) * 1.0d-2
    bolsig_reslt(4, i) = bolsig_reslt(4, i) * 1.0d-2 / density_loc
    bolsig_reslt(5, i) = bolsig_reslt(5, i) * 1.0d-2
    bolsig_reslt(6, i) = bolsig_reslt(6, i) * 1.0d-2
    bolsig_reslt(7:,i) = bolsig_reslt(7:,i) * 1.0d6
  endif
  ZDPlasKin_cfg(3:12) = bolsig_reslt(:10,i)
  bolsig_rates(:)     = bolsig_reslt(11:,i)
  return
end subroutine ZDPlasKin_bolsig_rates
!-----------------------------------------------------------------------------------------------------------------------------------
!
! get index of species
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_get_species_index(str,i)
  implicit none
  character(*), intent(in ) :: str
  integer,      intent(out) :: i
  character(species_length) :: string
  integer :: j, istr
  if(.not. lZDPlasKin_init) call ZDPlasKin_init()
  string = trim(adjustl(str))
  istr   = len_trim(string)
  do i = 1, istr
    j = iachar(string(i:i))
    if(j>=97 .and. j<=122) string(i:i) = achar(j-32)
  enddo
  i = 0
  j = 0
  do while(i==0 .and. j<species_max)
    j = j + 1
    if(string(1:istr) == trim(species_name(j))) i = j
  enddo
  if(i <= 0) &
    call ZDPlasKin_stop("ZDPlasKin ERROR: cannot identify species <"//trim(str)//"> (subroutine ZDPlasKin_get_species_index)")
  return
end subroutine ZDPlasKin_get_species_index
!-----------------------------------------------------------------------------------------------------------------------------------
!
! set/get density for species
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_set_density(string,DENS,LDENS_CONST)
  implicit none
  character(*), intent(in) :: string
  logical, optional, intent(in) :: LDENS_CONST
  double precision, optional, intent(in) :: DENS
  integer :: i
  call ZDPlasKin_get_species_index(string,i)
  if( present(DENS) ) density(i) = DENS
  if( present(LDENS_CONST) ) then
    density_constant(i) = LDENS_CONST
    ldensity_constant   = any( density_constant(:) )
  endif
  return
end subroutine ZDPlasKin_set_density
subroutine ZDPlasKin_get_density(string,DENS,LDENS_CONST)
  implicit none
  character(*), intent(in ) :: string
  logical, optional, intent(out) :: LDENS_CONST
  double precision, optional, intent(out) :: DENS
  integer :: i
  call ZDPlasKin_get_species_index(string,i)
  if( present( DENS)       )  DENS       = density(i)
  if( present(LDENS_CONST) ) LDENS_CONST = density_constant(i)
  return
end subroutine ZDPlasKin_get_density
!-----------------------------------------------------------------------------------------------------------------------------------
!
! get total densities
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_get_density_total(ALL_SPECIES,ALL_NEUTRAL,ALL_ION_POSITIVE,ALL_ION_NEGATIVE,ALL_CHARGE)
  double precision, optional, intent(out) :: ALL_SPECIES, ALL_NEUTRAL, ALL_ION_POSITIVE, ALL_ION_NEGATIVE, ALL_CHARGE
  if(.not. lZDPlasKin_init) call ZDPlasKin_init()
  if( present(ALL_SPECIES)      ) ALL_SPECIES      = sum(density(:))
  if( present(ALL_NEUTRAL)      ) ALL_NEUTRAL      = sum(density(:), mask = species_charge(:)==0)
  if( present(ALL_ION_POSITIVE) ) ALL_ION_POSITIVE = sum(density(:), mask = species_charge(:)>0)
  if( present(ALL_ION_NEGATIVE) ) ALL_ION_NEGATIVE = sum(density(:), mask = species_charge(:)<0) - density(species_electrons)
  if( present(ALL_CHARGE)       ) ALL_CHARGE       = sum(density(:) * dble(species_charge(:)))
  return
end subroutine ZDPlasKin_get_density_total
!-----------------------------------------------------------------------------------------------------------------------------------
!
! get species source terms & reaction rates
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_get_rates(SOURCE_TERMS,REACTION_RATES,SOURCE_TERMS_MATRIX,MEAN_DENSITY, &
                               MEAN_SOURCE_TERMS,MEAN_REACTION_RATES,MEAN_SOURCE_TERMS_MATRIX)
  double precision, optional, intent(out) :: SOURCE_TERMS(species_max), REACTION_RATES(reactions_max), &
                                             SOURCE_TERMS_MATRIX(species_max,reactions_max), MEAN_DENSITY(species_max), &
                                             MEAN_SOURCE_TERMS(species_max), MEAN_REACTION_RATES(reactions_max), &
                                             MEAN_SOURCE_TERMS_MATRIX(species_max,reactions_max)
  if(.not. lZDPlasKin_init) call ZDPlasKin_init()
  if(present(SOURCE_TERMS) .or. present(REACTION_RATES) .or. present(SOURCE_TERMS_MATRIX)) then
    dens_loc(1:species_max,0) = 0.5d0 * ( density(:) + abs( density(:) ) )
    if( lgas_heating ) dens_loc(species_max+1,0) = ZDPlasKin_cfg(1)
    call ZDPlasKin_fex(vode_neq,tsav,dens_loc(:,0),dens_loc(:,1))
    if( present(SOURCE_TERMS)                 ) SOURCE_TERMS(:)   = dens_loc(1:species_max,1)
    if( present(REACTION_RATES)               ) REACTION_RATES(:) = rrt(:)
    if( present(SOURCE_TERMS_MATRIX)          ) call ZDPlasKin_reac_source_matrix(rrt(:),SOURCE_TERMS_MATRIX(:,:))
  endif
  if(present(MEAN_DENSITY)        .or. present(MEAN_SOURCE_TERMS) .or. &
     present(MEAN_REACTION_RATES) .or. present(MEAN_SOURCE_TERMS_MATRIX)) then
    if( lstat_accum ) then
      if(stat_time > 0.0d0) then
        if( present(MEAN_DENSITY)             ) MEAN_DENSITY        = stat_dens(:) / stat_time
        if( present(MEAN_SOURCE_TERMS)        ) MEAN_SOURCE_TERMS   = stat_src(:)  / stat_time
        if( present(MEAN_REACTION_RATES)      ) MEAN_REACTION_RATES = stat_rrt(:)  / stat_time
        if( present(MEAN_SOURCE_TERMS_MATRIX) ) then
          call ZDPlasKin_reac_source_matrix(stat_rrt(:),MEAN_SOURCE_TERMS_MATRIX(:,:))
          MEAN_SOURCE_TERMS_MATRIX(:,:)  =  MEAN_SOURCE_TERMS_MATRIX(:,:) / stat_time
        endif
      else
        dens_loc(1:species_max,0) = 0.5d0 * ( density(:) + abs( density(:) ) )
        if( lgas_heating ) dens_loc(species_max+1,0) = ZDPlasKin_cfg(1)
        call ZDPlasKin_fex(vode_neq,tsav,dens_loc(:,0),dens_loc(:,1))
        if( present(MEAN_DENSITY)             ) MEAN_DENSITY        = density(:)
        if( present(MEAN_SOURCE_TERMS)        ) MEAN_SOURCE_TERMS   = dens_loc(1:species_max,1)
        if( present(MEAN_REACTION_RATES)      ) MEAN_REACTION_RATES = rrt(:)
        if( present(MEAN_SOURCE_TERMS_MATRIX) ) call ZDPlasKin_reac_source_matrix(rrt(:),MEAN_SOURCE_TERMS_MATRIX(:,:))
      endif
    else
      call ZDPlasKin_stop("ZDPlasKin ERROR: set statistics acquisition ON before (subroutine ZDPlasKin_get_rates)")
    endif
  endif
  return
end subroutine ZDPlasKin_get_rates
!-----------------------------------------------------------------------------------------------------------------------------------
!
! reaction scaling
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_set_reaction_scale(IREACTION,SCALE_VALUE)
  implicit none
  integer, intent(in) :: IREACTION
  double precision, intent(in) :: SCALE_VALUE
  if( IREACTION < 1 .or. IREACTION > reactions_max ) then
    call ZDPlasKin_stop("ZDPlasKin ERROR: reaction index is out of range (ZDPlasKin_set_reaction_scale)")
  endif
  if( SCALE_VALUE < 0.0d0 ) then
    call ZDPlasKin_stop("ZDPlasKin ERROR: reaction scale must be non-negative (ZDPlasKin_set_reaction_scale)")
  endif
  reaction_scale(IREACTION) = SCALE_VALUE
  if(vode_istate /= 1) vode_istate = 3
  return
end subroutine ZDPlasKin_set_reaction_scale
subroutine ZDPlasKin_reset_reaction_scale()
  implicit none
  reaction_scale(:) = 1.0d0
  if(vode_istate /= 1) vode_istate = 3
  return
end subroutine ZDPlasKin_reset_reaction_scale
!-----------------------------------------------------------------------------------------------------------------------------------
!
! set config
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_set_config(ATOL,RTOL,SILENCE_MODE,STAT_ACCUM,QTPLASKIN_SAVE,QTPLASKIN_RTOL_IN, &
                                QTPLASKIN_RATES_STRIDE_IN,BOLSIG_EE_FRAC,BOLSIG_IGNORE_GAS_TEMPERATURE)
  use dvode_f90_m, only : set_intermediate_opts
  implicit none
  logical, optional, intent(in) :: SILENCE_MODE, STAT_ACCUM, QTPLASKIN_SAVE, BOLSIG_IGNORE_GAS_TEMPERATURE
  double precision, optional, intent(in) :: ATOL, RTOL, QTPLASKIN_RTOL_IN, BOLSIG_EE_FRAC
  integer, optional, intent(in) :: QTPLASKIN_RATES_STRIDE_IN
  integer :: i
  logical, save :: lfirst = .true.
  integer, save :: bounded_components(vode_neq)
  double precision :: atol_loc, rtol_loc
  double precision, save :: atol_save = -1.0d0, rtol_save = -1.0d0
  if( lfirst ) then
    if(.not. lZDPlasKin_init) call ZDPlasKin_init()
    do i = 1, vode_neq
      bounded_components(i) = i
    enddo
    lfirst = .false.
  endif
  if( present(SILENCE_MODE) ) lprint = ( .not. SILENCE_MODE )
  if( present(BOLSIG_EE_FRAC) ) bolsig_eecol_frac = 0.5d0 * ( BOLSIG_EE_FRAC + abs(BOLSIG_EE_FRAC) )
  if( present(BOLSIG_IGNORE_GAS_TEMPERATURE) ) lbolsig_ignore_gas_temp = BOLSIG_IGNORE_GAS_TEMPERATURE
  if( present(QTPLASKIN_RTOL_IN) ) then
    if( QTPLASKIN_RTOL_IN < 0.0d0 ) then
      call ZDPlasKin_stop("ZDPlasKin ERROR: QTPLASKIN_RTOL_IN must be non-negative (ZDPlasKin_set_config)")
    endif
    qtplaskin_rtol = QTPLASKIN_RTOL_IN
  endif
  if( present(QTPLASKIN_RATES_STRIDE_IN) ) then
    if( QTPLASKIN_RATES_STRIDE_IN < 1 ) then
      call ZDPlasKin_stop("ZDPlasKin ERROR: QTPLASKIN_RATES_STRIDE_IN must be positive (ZDPlasKin_set_config)")
    endif
    qtplaskin_rates_stride = QTPLASKIN_RATES_STRIDE_IN
  endif
  if( present(STAT_ACCUM) ) then
    if( lprint ) then
      if(lstat_accum .neqv. STAT_ACCUM) then
        if( STAT_ACCUM ) then
          write(*,"(A)") "ZDPlasKin INFO: set statistic acquisition ON ..."
        else
          write(*,"(A)") "ZDPlasKin INFO: set statistic acquisition OFF ..."
        endif
      elseif( STAT_ACCUM ) then
          write(*,"(A)") "ZDPlasKin INFO: reset statistic acquisition data ..."
      endif
    endif
    stat_dens(:) = 0.0d0
    stat_src(:)  = 0.0d0
    stat_rrt(:)  = 0.0d0
    stat_time    = 0.0d0
    lstat_accum  = STAT_ACCUM
  endif
  if( present(QTPLASKIN_SAVE) ) then
    if( lprint ) then
      if(lqtplaskin .neqv. QTPLASKIN_SAVE) then
        if( QTPLASKIN_SAVE ) then
          write(*,"(A)") "ZDPlasKin INFO: set autosave in QTplaskin format ON ..."
        else
          write(*,"(A)") "ZDPlasKin INFO: set autosave in QTplaskin format OFF ..."
        endif
      endif
    endif
    lqtplaskin = QTPLASKIN_SAVE
  endif
  if( present(ATOL) ) then
    atol_loc = ATOL
  else
    atol_loc = atol_save
  endif
  if( present(RTOL) ) then
    rtol_loc = RTOL
  else
    rtol_loc = rtol_save
  endif
  if(min(atol_loc,rtol_loc)<0.0d0 .or. max(atol_loc,rtol_loc)<=0.0d0) &
    call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined ATOL/RTOL (ZDPlasKin_set_config)")
  if(atol_loc/=atol_save .or. rtol_loc/=rtol_save) then
    atol_save = atol_loc
    rtol_save = rtol_loc
    if( lprint ) write(*,"(2(A,1pd9.2),A)") "ZDPlasKin INFO: set accuracy", atol_save, " (absolute) &", rtol_save, " (relative)"
    dens_loc(:,0) = 0.0d0
    dens_loc(:,1) = huge(dens_loc)
    vode_options  = set_intermediate_opts(abserr=atol_save,relerr=rtol_save, &
                                          dense_j=.true.,user_supplied_jacobian=.true., &
                                          constrained=bounded_components(:),clower=dens_loc(:,0),cupper=dens_loc(:,1))
    if(vode_istate /= 1) vode_istate = 3
  endif
  return
end subroutine ZDPlasKin_set_config
!-----------------------------------------------------------------------------------------------------------------------------------
!
! set/get conditions
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_set_conditions(GAS_TEMPERATURE,REDUCED_FREQUENCY,REDUCED_FIELD, &
                                    ELEC_TEMPERATURE,GAS_HEATING,SPEC_HEAT_RATIO,HEAT_SOURCE,SOFT_RESET)
  implicit none
  double precision, optional, intent(in) :: GAS_TEMPERATURE, REDUCED_FREQUENCY, REDUCED_FIELD, ELEC_TEMPERATURE, &
                                            SPEC_HEAT_RATIO, HEAT_SOURCE
  logical,          optional, intent(in) :: GAS_HEATING, SOFT_RESET
  if(.not. lZDPlasKin_init) call ZDPlasKin_init()
  if( present(GAS_TEMPERATURE) ) then
    if(GAS_TEMPERATURE <= 0.0d0) &
      call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined GAS_TEMPERATURE (subroutine ZDPlasKin_set_conditions)")
    ZDPlasKin_cfg(1) = GAS_TEMPERATURE
  endif
  if( present(REDUCED_FREQUENCY) ) then
    if(REDUCED_FREQUENCY < 0.0d0) &
      call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined REDUCED_FREQUENCY (subroutine ZDPlasKin_set_conditions)")
    ZDPlasKin_cfg(2) = REDUCED_FREQUENCY
  endif
  if( present(REDUCED_FIELD) ) then
    if(REDUCED_FIELD < 0.0d0) &
      call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined REDUCED_FIELD (subroutine ZDPlasKin_set_conditions)")
    ZDPlasKin_cfg(3) = REDUCED_FIELD
  endif
  if( present(SOFT_RESET) ) then
    if( SOFT_RESET ) vode_istate = 1
  endif
  if( present(ELEC_TEMPERATURE) ) then
    if(ELEC_TEMPERATURE < 0.0d0) &
      call ZDPlasKin_stop("ZDPlasKin ERROR: wrong or undefined ELEC_TEMPERATURE (subroutine ZDPlasKin_set_conditions)")
    if(ELEC_TEMPERATURE > 0.0d0) then
      lbolsig_Maxwell_EEDF = .true.
    else
      lbolsig_Maxwell_EEDF = .false.
    endif
    ZDPlasKin_cfg(4) = ELEC_TEMPERATURE
  endif
  if( present(GAS_HEATING) ) then
    if(lgas_heating .neqv. GAS_HEATING) then
      if( GAS_HEATING ) then
        if(present(SPEC_HEAT_RATIO) .or. ZDPlasKin_cfg(13)>0.0d0) then
          if( lprint ) write(*,"(A)") "ZDPlasKin INFO: set gas heating ON ..."
        else
          ZDPlasKin_cfg(13) = 2.0d0/3.0d0
          if( lprint ) write(*,"(A,1pd9.2)") "ZDPlasKin INFO: set gas heating ON; specific heat ratio =", ZDPlasKin_cfg(13) + 1.0d0
        endif
      else
        if( lprint ) write(*,"(A)") "ZDPlasKin INFO: set gas heating OFF ..."
      endif
      lgas_heating = GAS_HEATING
    endif
  endif
  if( present(SPEC_HEAT_RATIO) ) then
    if(SPEC_HEAT_RATIO > 1.0d0) then
      ZDPlasKin_cfg(13) = SPEC_HEAT_RATIO - 1.0d0
      if( lprint ) write(*,"(A,1pd9.2)") "ZDPlasKin INFO: set specific heat ratio =", ZDPlasKin_cfg(13) + 1.0d0
    else
      call ZDPlasKin_stop("ZDPlasKin ERROR: wrong value of SPEC_HEAT_RATIO (subroutine ZDPlasKin_set_conditions)")
    endif
  endif
  if( present(HEAT_SOURCE) ) then
    ZDPlasKin_cfg(14) = HEAT_SOURCE
    if( lprint ) write(*,"(A,1pd9.2,A)") "ZDPlasKin INFO: set heat source =", ZDPlasKin_cfg(14), " W/cm3"
  endif
end subroutine ZDPlasKin_set_conditions
subroutine ZDPlasKin_get_conditions(GAS_TEMPERATURE,REDUCED_FREQUENCY,REDUCED_FIELD, &
                                    ELEC_TEMPERATURE,ELEC_DRIFT_VELOCITY,ELEC_DIFF_COEFF,ELEC_MOBILITY_N, &
                                    ELEC_MU_EPS_N,ELEC_DIFF_EPS_N,ELEC_FREQUENCY_N, &
                                    ELEC_POWER_N,ELEC_POWER_ELASTIC_N,ELEC_POWER_INELASTIC_N,ELEC_EEDF)
  implicit none
  double precision, optional, intent(out) :: GAS_TEMPERATURE, REDUCED_FREQUENCY, REDUCED_FIELD, &
                                             ELEC_TEMPERATURE, ELEC_DRIFT_VELOCITY, ELEC_DIFF_COEFF, ELEC_MOBILITY_N, &
                                             ELEC_MU_EPS_N, ELEC_DIFF_EPS_N, ELEC_FREQUENCY_N, &
                                             ELEC_POWER_N, ELEC_POWER_ELASTIC_N, ELEC_POWER_INELASTIC_N
  double precision, optional, dimension(:,:), intent(out) :: ELEC_EEDF
  integer :: i
  double precision :: x,y
  if(.not. lZDPlasKin_init) call ZDPlasKin_init()
  if( present(ELEC_EEDF) ) then
    call ZDPlasKin_bolsig_rates(lbolsig_force=.true.)
  else
    call ZDPlasKin_bolsig_rates()
  endif
  if( present(GAS_TEMPERATURE)        ) GAS_TEMPERATURE        = ZDPlasKin_cfg(1)
  if( present(REDUCED_FREQUENCY)      ) REDUCED_FREQUENCY      = ZDPlasKin_cfg(2)
  if( present(REDUCED_FIELD)          ) REDUCED_FIELD          = ZDPlasKin_cfg(3)
  if( present(ELEC_TEMPERATURE)       ) ELEC_TEMPERATURE       = ZDPlasKin_cfg(4)
  if( present(ELEC_DRIFT_VELOCITY)    ) ELEC_DRIFT_VELOCITY    = ZDPlasKin_cfg(5) * ZDPlasKin_cfg(3) * 1.0d-17
  if( present(ELEC_DIFF_COEFF)        ) ELEC_DIFF_COEFF        = ZDPlasKin_cfg(6)
  if( present(ELEC_MOBILITY_N)        ) ELEC_MOBILITY_N        = ZDPlasKin_cfg(5)
  if( present(ELEC_MU_EPS_N)          ) ELEC_MU_EPS_N          = ZDPlasKin_cfg(7)
  if( present(ELEC_DIFF_EPS_N)        ) ELEC_DIFF_EPS_N        = ZDPlasKin_cfg(8)
  if( present(ELEC_FREQUENCY_N)       ) ELEC_FREQUENCY_N       = ZDPlasKin_cfg(9)
  if( present(ELEC_POWER_N)           ) ELEC_POWER_N           = ZDPlasKin_cfg(10)
  if( present(ELEC_POWER_ELASTIC_N)   ) ELEC_POWER_ELASTIC_N   = ZDPlasKin_cfg(11)
  if( present(ELEC_POWER_INELASTIC_N) ) ELEC_POWER_INELASTIC_N = ZDPlasKin_cfg(12)
  if( present(ELEC_EEDF) ) then
    ELEC_EEDF = 0d0
  	 if( size(ELEC_EEDF,dim=1) < 2 ) then
      if(lprint) write(*,"(A)") &
  	     "ZDPlasKin WARNING: insufficient first dimention of array ELEC_EEDF (subroutine ZDPlasKin_get_conditions)"
  	  else
  		y = 1.0d0
  		do i = 1, size(ELEC_EEDF,dim=2)
  		  call ZDPlasKin_bolsig_GetEEDF(i,x,y)
  		  if( x >= 0d0 .and. y > 0d0) then
  			ELEC_EEDF(1,i) = x
  			ELEC_EEDF(2,i) = y
  		  else
  			exit
  		  endif
  		enddo
  		if(lprint .and. y>0d0) write(*,"(A)") &
  		  "ZDPlasKin WARNING: insufficient second dimention of array ELEC_EEDF (subroutine ZDPlasKin_get_conditions)"
     endif
  endif
end subroutine ZDPlasKin_get_conditions
!-----------------------------------------------------------------------------------------------------------------------------------
!
! reset
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_reset()
  implicit none
  vode_istate         =  1
  density(:)          =  0.0d0
  ZDPlasKin_cfg(:)    =  0.0d0
  ldensity_constant   = .false.
  density_constant(:) = .false.
  lreaction_block(:)  = .false.
  lprint              = .true.
  lstat_accum         = .false.
  lqtplaskin          = .false.
  lqtplaskin_first    = .true.
  lgas_heating        = .false.
  reaction_scale(:)       = 1.0d0
  qtplaskin_rtol          = qtplaskin_rtol_def
  qtplaskin_rates_stride  = qtplaskin_rates_stride_def
  bolsig_eecol_frac       = bolsig_eecol_frac_def
  lbolsig_ignore_gas_temp = .false.
  lbolsig_Maxwell_EEDF    = .false.
  write(*,"(A)") "ZDPlasKin INFO: reset data and configuration"
  call ZDPlasKin_set_config(ATOL=vode_atol,RTOL=vode_rtol)
  return
end subroutine ZDPlasKin_reset
!-----------------------------------------------------------------------------------------------------------------------------------
!
! stop
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_stop(string)
  implicit none
  character(*), intent(in) :: string
  if(string /= "") write(*,"(A)") trim(string)
  write(*,"(A,$)") "PRESS ENTER TO EXIT ... "
  read(*,*)
  stop
end subroutine ZDPlasKin_stop
!-----------------------------------------------------------------------------------------------------------------------------------
!
! save data to file
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_write_file(FILE_SPECIES,FILE_REACTIONS,FILE_SOURCE_MATRIX,FILE_UNIT)
  implicit none
  character(*), optional, intent(in) :: FILE_SPECIES, FILE_REACTIONS, FILE_SOURCE_MATRIX
  integer, optional, intent(in) :: FILE_UNIT
  logical :: lerror
  integer :: i
  if( present(FILE_UNIT) ) ifile_unit = FILE_UNIT
  if( present(FILE_SPECIES) ) then
    lerror = .true.
    open(ifile_unit,file=trim(adjustl(FILE_SPECIES)),action="write",err=100)
    do i = 1, species_max
      write(ifile_unit,111,err=100) i, species_name(i)
    enddo
    lerror = .false.
100 if( lerror ) call ZDPlasKin_stop("ZDPlasKin ERROR: cannot write to file <" &
                                    // trim(adjustl(FILE_SPECIES)) // "> (subroutine ZDPlasKin_write_file)")
    close(ifile_unit)
111 format(i2,1x,A7)
  endif
  if( present(FILE_REACTIONS) ) then
    lerror = .true.
    open(ifile_unit,file=trim(adjustl(FILE_REACTIONS)),action="write",err=200)
    do i = 1, reactions_max
      write(ifile_unit,211,err=200) i, reaction_sign(i)
    enddo
    lerror = .false.
200 if( lerror ) call ZDPlasKin_stop("ZDPlasKin ERROR: cannot write to file <" &
                                    // trim(adjustl(FILE_REACTIONS)) // "> (subroutine ZDPlasKin_write_file)")
    close(ifile_unit)
211 format(i3,1x,A35)
  endif
  if( present(FILE_SOURCE_MATRIX) ) then
    if( lstat_accum ) then
      call ZDPlasKin_reac_source_matrix(stat_rrt(:),mrtm(:,:))
      if(stat_time > 0.0d0) mrtm(:,:) = mrtm(:,:) / stat_time
    else
      call ZDPlasKin_stop("ZDPlasKin ERROR: set statistics acquisition ON before (subroutine ZDPlasKin_write_file)")
    endif
    lerror = .true.
    open(ifile_unit,file=trim(adjustl(FILE_SOURCE_MATRIX)),action="write",err=300)
    write(ifile_unit,311,err=300) ( i, i = 1, species_max )
    write(ifile_unit,312,err=300) "N", "reaction", ( trim(species_name(i)), i = 1, species_max )
    do i = 1, reactions_max
      write(ifile_unit,313,err=300) i, reaction_sign(i), mrtm(:,i)
    enddo
    lerror = .false.
300 if( lerror ) call ZDPlasKin_stop("ZDPlasKin ERROR: cannot write to file <" &
                                    // trim(adjustl(FILE_SOURCE_MATRIX)) // "> (subroutine ZDPlasKin_write_file)")
    close(ifile_unit)
311 format(401x,45(1x,i9))
312 format(A3,1x,A35,1x,45(1x,A9))
313 format(i3,1x,A35,1x,45(1x,1pd9.2))
  endif
  return
end subroutine ZDPlasKin_write_file
!-----------------------------------------------------------------------------------------------------------------------------------
!
! save data in qtplaskin format
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_write_qtplaskin(time,LFORCE_WRITE)
  implicit none
  double precision, intent(in) :: time
  logical, optional, intent(in) :: LFORCE_WRITE
  integer, parameter :: idef_data = 5
  character(24), parameter :: qtplaskin_names(idef_data) = (/ "Reduced field [Td]      ", "Gas temperature [K]     ", &
                                  "Electron temperature [K]", "Current density [A/cm2] ", "Power density [W/cm3]   " /)
  double precision, save :: densav(0:species_max,2) = -huge(densav)
  double precision :: rtol, cond(idef_data)
  logical, save :: lfirst = .true.
  logical :: lerror, lwrite_rates
  integer, save :: iuser_data = 0, irates_since_write = 0
  integer :: i
  if( time < densav(0,1) ) lfirst = .true.
  if( lfirst ) then
    irates_since_write = 0
    call ZDPlasKin_write_file(FILE_SPECIES="qt_species_list.txt",FILE_REACTIONS="qt_reactions_list.txt")
    if( allocated(qtplaskin_user_data) ) then
      iuser_data = size(qtplaskin_user_data)
      iuser_data = min(iuser_data,90)
      if( iuser_data > 0 ) then
        if( allocated(qtplaskin_user_names) ) then
          if( size(qtplaskin_user_names) /= iuser_data ) deallocate(qtplaskin_user_names)
        endif
        if( .not. allocated(qtplaskin_user_names) ) then
          allocate(qtplaskin_user_names(iuser_data))
          do i = 1, iuser_data
            write(qtplaskin_user_names(i),"(A,i2.2)") "user defined #", i
          enddo
        endif
      endif
    endif
    lerror = .true.
    open(ifile_unit,file="qt_conditions_list.txt",action="write",err=100)
    do i = 1, idef_data
      write(ifile_unit,"(i3,1x,A)",err=100) i, trim(adjustl(qtplaskin_names(i)))
    enddo
    if( iuser_data > 0 ) then
      do i = 1, iuser_data
        write(ifile_unit,"(i3,1x,A)",err=100) (i+idef_data), trim(adjustl(qtplaskin_user_names(i)))
      enddo
    endif
    lerror = .false.
100 if( lerror ) call ZDPlasKin_stop("ZDPlasKin ERROR: cannot write to file " // &
                                     "<qt_conditions_list.txt> (subroutine writer_save_qtplaskin)")
    close(ifile_unit)
    rrt(:) = 1.0d0
    call ZDPlasKin_reac_source_matrix(rrt(:),mrtm(:,:))
    open(ifile_unit,file="qt_matrix.txt",action="write",err=200)
    do i = 1, species_max
      write(ifile_unit,"(518(i3))",err=200) int(mrtm(i,:))
    enddo
    lerror = .false.
200 if( lerror ) call ZDPlasKin_stop("ZDPlasKin ERROR: cannot write to file " // &
                                     "<qt_matrix.txt> (subroutine writer_save_qtplaskin)")
    close(ifile_unit)
    open(ifile_unit,file="qt_densities.txt",action="write",err=300)
    write(ifile_unit,"(1x,A14,45(111x,i2.2))",err=300) "Time_s", ( i, i = 1, species_max )
    lerror = .false.
300 if( lerror ) call ZDPlasKin_stop("ZDPlasKin ERROR: cannot write to file " // &
                                     "<qt_densities.txt> (subroutine writer_save_qtplaskin)")
    close(ifile_unit)
    open(ifile_unit,file="qt_conditions.txt",action="write",err=400)
    write(ifile_unit,"(1x,A12,$)",err=400) "Time_s"
    do i = 1, idef_data + iuser_data
      write(ifile_unit,"(11x,i2.2,$)",err=400) i
    enddo
    write(ifile_unit,*,err=400)
    lerror = .false.
400 if( lerror ) call ZDPlasKin_stop("ZDPlasKin ERROR: cannot write to file " // &
                                     "<qt_conditions.txt> (subroutine writer_save_qtplaskin)")
    close(ifile_unit)
    open(ifile_unit,file="qt_rates.txt",action="write",err=500)
    write(ifile_unit,"(1x,A12,518(101x,i3.3))",err=500) "Time_s", ( i, i = 1, reactions_max )
    lerror = .false.
500 if( lerror ) call ZDPlasKin_stop("ZDPlasKin ERROR: cannot write to file " // &
                                     "<qt_rates.txt> (subroutine writer_save_qtplaskin)")
    close(ifile_unit)
  endif
  if( present(LFORCE_WRITE) ) then
    if( LFORCE_WRITE ) lfirst = .true.
  endif
  rtol = 10.0d0 ** ( floor( log10( abs(densav(0,1)) + tiny(rtol) ) ) - 6 )
  if( ( time - densav(0,1) ) >= rtol .or. lfirst ) then
    densav(0,2) = time
    densav(1:species_max,2) = density(:)
    where( densav(:,2) < 1.0d-99 ) densav(:,2) = 0.0d0
    if( time > 2.0d0 * densav(0,1) ) then
      rtol = huge(rtol)
    else
      rtol = maxval( abs(densav(1:,1)-densav(1:,2)) / ( abs(densav(1:,1)+densav(1:,2))/2.0d0 + qtplaskin_atol ) )
    endif
    if( rtol > qtplaskin_rtol .or. lfirst ) then
      open(ifile_unit,file="qt_densities.txt",access="append")
      write(ifile_unit,"(1pe15.6,45(1pe13.4))") densav(0,2), densav(1:,2)
      close(ifile_unit)
      open(ifile_unit,file="qt_conditions.txt",access="append")
      cond(1) = ZDPlasKin_cfg(3)
      cond(2) = ZDPlasKin_cfg(1)
      cond(3) = ZDPlasKin_cfg(4)
      cond(4) = q_elem * density(species_electrons) * ZDPlasKin_cfg(5) * ZDPlasKin_cfg(3) * 1.0d-17
      call ZDPlasKin_get_density_total(ALL_NEUTRAL=cond(5))
      cond(5) = cond(4) * cond(5) * ZDPlasKin_cfg(3) * 1.0d-17
      where( abs(cond(:)) < 1.0d-99 ) cond(:) = 0.0d0
      write(ifile_unit,"(6(1pe13.4),$)") densav(0,2), cond(:)
      if( iuser_data > 0 ) then
        where( abs(qtplaskin_user_data(1:iuser_data)) < 1.0d-99 ) qtplaskin_user_data(1:iuser_data) = 0.0d0
        write(ifile_unit,"(90(1pe13.4))") qtplaskin_user_data(1:iuser_data)
      else
        write(ifile_unit,*)
      endif
      close(ifile_unit)
      lwrite_rates = lfirst
      if( .not. lwrite_rates ) then
        irates_since_write = irates_since_write + 1
        if( irates_since_write >= qtplaskin_rates_stride ) lwrite_rates = .true.
      endif
      if( lwrite_rates ) then
        call ZDPlasKin_get_rates(REACTION_RATES=rrt_loc)
        where( abs(rrt_loc(:)) < 1.0d-99 ) rrt_loc(:) = 0.0d0
        open(ifile_unit,file="qt_rates.txt",access="append")
        write(ifile_unit,"(508(1pe13.4))") densav(0,2), rrt_loc(:)
        close(ifile_unit)
        irates_since_write = 0
      endif
      densav(:,1) = densav(:,2)
    endif
  endif
  lfirst = .false.
  lqtplaskin_first = .false.
  return
end subroutine ZDPlasKin_write_qtplaskin
!-----------------------------------------------------------------------------------------------------------------------------------
!
! reaction sensitivity acquisition
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_reac_source_matrix(reac_rate_local,reac_source_local)
  implicit none
  double precision, intent(in)  :: reac_rate_local(reactions_max)
  double precision, intent(out) :: reac_source_local(species_max,reactions_max)
  reac_source_local(:,:) = 0.0d0
  reac_source_local(02,002) = + reac_rate_local(002) 
  reac_source_local(03,002) = - reac_rate_local(002) 
  reac_source_local(13,002) = + reac_rate_local(002) 
  reac_source_local(02,003) = - reac_rate_local(003) 
  reac_source_local(14,003) = + reac_rate_local(003) 
  reac_source_local(01,005) = + reac_rate_local(005) 
  reac_source_local(04,005) = - reac_rate_local(005) 
  reac_source_local(28,005) = + reac_rate_local(005) 
  reac_source_local(01,007) = + reac_rate_local(007) 
  reac_source_local(05,007) = - reac_rate_local(007) 
  reac_source_local(29,007) = + reac_rate_local(007) 
  reac_source_local(01,008) = + reac_rate_local(008) 
  reac_source_local(04,008) = + reac_rate_local(008) 
  reac_source_local(05,008) = - reac_rate_local(008) 
  reac_source_local(28,008) = + reac_rate_local(008) 
  reac_source_local(04,009) = + reac_rate_local(009) * 2.d0
  reac_source_local(05,009) = - reac_rate_local(009) 
  reac_source_local(01,010) = - reac_rate_local(010) 
  reac_source_local(04,010) = + reac_rate_local(010) 
  reac_source_local(05,010) = - reac_rate_local(010) 
  reac_source_local(27,010) = + reac_rate_local(010) 
  reac_source_local(05,011) = - reac_rate_local(011) 
  reac_source_local(09,011) = + reac_rate_local(011) 
  reac_source_local(05,012) = - reac_rate_local(012) 
  reac_source_local(10,012) = + reac_rate_local(012) 
  reac_source_local(05,013) = - reac_rate_local(013) 
  reac_source_local(11,013) = + reac_rate_local(013) 
  reac_source_local(05,014) = - reac_rate_local(014) 
  reac_source_local(12,014) = + reac_rate_local(014) 
  reac_source_local(05,015) = - reac_rate_local(015) 
  reac_source_local(12,015) = + reac_rate_local(015) 
  reac_source_local(05,016) = - reac_rate_local(016) 
  reac_source_local(12,016) = + reac_rate_local(016) 
  reac_source_local(05,017) = - reac_rate_local(017) 
  reac_source_local(12,017) = + reac_rate_local(017) 
  reac_source_local(05,018) = - reac_rate_local(018) 
  reac_source_local(12,018) = + reac_rate_local(018) 
  reac_source_local(05,019) = - reac_rate_local(019) 
  reac_source_local(12,019) = + reac_rate_local(019) 
  reac_source_local(05,020) = - reac_rate_local(020) 
  reac_source_local(12,020) = + reac_rate_local(020) 
  reac_source_local(05,021) = - reac_rate_local(021) 
  reac_source_local(12,021) = + reac_rate_local(021) 
  reac_source_local(01,023) = + reac_rate_local(023) 
  reac_source_local(02,023) = + reac_rate_local(023) 
  reac_source_local(03,023) = - reac_rate_local(023) 
  reac_source_local(31,023) = + reac_rate_local(023) 
  reac_source_local(01,024) = + reac_rate_local(024) 
  reac_source_local(03,024) = - reac_rate_local(024) 
  reac_source_local(32,024) = + reac_rate_local(024) 
  reac_source_local(02,025) = + reac_rate_local(025) * 2.d0
  reac_source_local(03,025) = - reac_rate_local(025) 
  reac_source_local(03,026) = - reac_rate_local(026) 
  reac_source_local(15,026) = + reac_rate_local(026) 
  reac_source_local(03,027) = - reac_rate_local(027) 
  reac_source_local(15,027) = + reac_rate_local(027) 
  reac_source_local(03,028) = - reac_rate_local(028) 
  reac_source_local(16,028) = + reac_rate_local(028) 
  reac_source_local(03,029) = - reac_rate_local(029) 
  reac_source_local(17,029) = + reac_rate_local(029) 
  reac_source_local(03,030) = - reac_rate_local(030) 
  reac_source_local(18,030) = + reac_rate_local(030) 
  reac_source_local(03,031) = - reac_rate_local(031) 
  reac_source_local(19,031) = + reac_rate_local(031) 
  reac_source_local(03,032) = - reac_rate_local(032) 
  reac_source_local(20,032) = + reac_rate_local(032) 
  reac_source_local(03,033) = - reac_rate_local(033) 
  reac_source_local(21,033) = + reac_rate_local(033) 
  reac_source_local(03,034) = - reac_rate_local(034) 
  reac_source_local(22,034) = + reac_rate_local(034) 
  reac_source_local(03,035) = - reac_rate_local(035) 
  reac_source_local(25,035) = + reac_rate_local(035) 
  reac_source_local(03,036) = - reac_rate_local(036) 
  reac_source_local(25,036) = + reac_rate_local(036) 
  reac_source_local(03,037) = - reac_rate_local(037) 
  reac_source_local(25,037) = + reac_rate_local(037) 
  reac_source_local(03,038) = - reac_rate_local(038) 
  reac_source_local(24,038) = + reac_rate_local(038) 
  reac_source_local(03,039) = - reac_rate_local(039) 
  reac_source_local(24,039) = + reac_rate_local(039) 
  reac_source_local(03,040) = - reac_rate_local(040) 
  reac_source_local(24,040) = + reac_rate_local(040) 
  reac_source_local(03,041) = - reac_rate_local(041) 
  reac_source_local(23,041) = + reac_rate_local(041) 
  reac_source_local(03,042) = - reac_rate_local(042) 
  reac_source_local(23,042) = + reac_rate_local(042) 
  reac_source_local(03,043) = - reac_rate_local(043) 
  reac_source_local(23,043) = + reac_rate_local(043) 
  reac_source_local(03,044) = - reac_rate_local(044) 
  reac_source_local(26,044) = + reac_rate_local(044) 
  reac_source_local(03,045) = - reac_rate_local(045) 
  reac_source_local(26,045) = + reac_rate_local(045) 
  reac_source_local(03,046) = - reac_rate_local(046) 
  reac_source_local(26,046) = + reac_rate_local(046) 
  reac_source_local(02,047) = + reac_rate_local(047) 
  reac_source_local(04,047) = + reac_rate_local(047) 
  reac_source_local(06,047) = - reac_rate_local(047) 
  reac_source_local(01,048) = + reac_rate_local(048) 
  reac_source_local(06,048) = - reac_rate_local(048) 
  reac_source_local(35,048) = + reac_rate_local(048) 
  reac_source_local(01,049) = + reac_rate_local(049) 
  reac_source_local(04,049) = + reac_rate_local(049) 
  reac_source_local(06,049) = - reac_rate_local(049) 
  reac_source_local(31,049) = + reac_rate_local(049) 
  reac_source_local(01,050) = + reac_rate_local(050) 
  reac_source_local(07,050) = - reac_rate_local(050) 
  reac_source_local(36,050) = + reac_rate_local(050) 
  reac_source_local(01,051) = + reac_rate_local(051) 
  reac_source_local(04,051) = + reac_rate_local(051) 
  reac_source_local(07,051) = - reac_rate_local(051) 
  reac_source_local(35,051) = + reac_rate_local(051) 
  reac_source_local(02,052) = + reac_rate_local(052) 
  reac_source_local(05,052) = + reac_rate_local(052) 
  reac_source_local(07,052) = - reac_rate_local(052) 
  reac_source_local(04,053) = + reac_rate_local(053) 
  reac_source_local(06,053) = + reac_rate_local(053) 
  reac_source_local(07,053) = - reac_rate_local(053) 
  reac_source_local(01,055) = + reac_rate_local(055) 
  reac_source_local(08,055) = - reac_rate_local(055) 
  reac_source_local(37,055) = + reac_rate_local(055) 
  reac_source_local(01,056) = + reac_rate_local(056) 
  reac_source_local(04,056) = + reac_rate_local(056) 
  reac_source_local(08,056) = - reac_rate_local(056) 
  reac_source_local(36,056) = + reac_rate_local(056) 
  reac_source_local(04,057) = + reac_rate_local(057) 
  reac_source_local(07,057) = + reac_rate_local(057) 
  reac_source_local(08,057) = - reac_rate_local(057) 
  reac_source_local(05,058) = + reac_rate_local(058) 
  reac_source_local(06,058) = + reac_rate_local(058) 
  reac_source_local(08,058) = - reac_rate_local(058) 
  reac_source_local(01,059) = + reac_rate_local(059) 
  reac_source_local(05,059) = + reac_rate_local(059) 
  reac_source_local(08,059) = - reac_rate_local(059) 
  reac_source_local(35,059) = + reac_rate_local(059) 
  reac_source_local(01,060) = + reac_rate_local(060) 
  reac_source_local(04,060) = + reac_rate_local(060) 
  reac_source_local(05,060) = + reac_rate_local(060) 
  reac_source_local(08,060) = - reac_rate_local(060) 
  reac_source_local(31,060) = + reac_rate_local(060) 
  reac_source_local(01,061) = + reac_rate_local(061) 
  reac_source_local(07,061) = + reac_rate_local(061) 
  reac_source_local(08,061) = - reac_rate_local(061) 
  reac_source_local(28,061) = + reac_rate_local(061) 
  reac_source_local(01,062) = + reac_rate_local(062) 
  reac_source_local(06,062) = + reac_rate_local(062) 
  reac_source_local(08,062) = - reac_rate_local(062) 
  reac_source_local(29,062) = + reac_rate_local(062) 
  reac_source_local(01,063) = - reac_rate_local(063) 
  reac_source_local(02,063) = + reac_rate_local(063) * 2.d0
  reac_source_local(32,063) = - reac_rate_local(063) 
  reac_source_local(01,064) = - reac_rate_local(064) 
  reac_source_local(02,064) = + reac_rate_local(064) 
  reac_source_local(13,064) = + reac_rate_local(064) 
  reac_source_local(32,064) = - reac_rate_local(064) 
  reac_source_local(01,065) = - reac_rate_local(065) 
  reac_source_local(02,065) = + reac_rate_local(065) 
  reac_source_local(14,065) = + reac_rate_local(065) 
  reac_source_local(32,065) = - reac_rate_local(065) 
  reac_source_local(01,066) = - reac_rate_local(066) 
  reac_source_local(02,066) = + reac_rate_local(066) 
  reac_source_local(03,066) = + reac_rate_local(066) 
  reac_source_local(33,066) = - reac_rate_local(066) 
  reac_source_local(01,067) = - reac_rate_local(067) 
  reac_source_local(02,067) = + reac_rate_local(067) 
  reac_source_local(25,067) = + reac_rate_local(067) 
  reac_source_local(33,067) = - reac_rate_local(067) 
  reac_source_local(01,068) = - reac_rate_local(068) 
  reac_source_local(02,068) = + reac_rate_local(068) 
  reac_source_local(24,068) = + reac_rate_local(068) 
  reac_source_local(33,068) = - reac_rate_local(068) 
  reac_source_local(01,069) = - reac_rate_local(069) 
  reac_source_local(03,069) = + reac_rate_local(069) * 2.d0
  reac_source_local(34,069) = - reac_rate_local(069) 
  reac_source_local(01,070) = - reac_rate_local(070) 
  reac_source_local(02,070) = + reac_rate_local(070) * 2.d0
  reac_source_local(03,070) = + reac_rate_local(070) 
  reac_source_local(34,070) = - reac_rate_local(070) 
  reac_source_local(01,071) = - reac_rate_local(071) 
  reac_source_local(04,071) = + reac_rate_local(071) * 2.d0
  reac_source_local(29,071) = - reac_rate_local(071) 
  reac_source_local(01,072) = - reac_rate_local(072) 
  reac_source_local(04,072) = + reac_rate_local(072) 
  reac_source_local(05,072) = + reac_rate_local(072) 
  reac_source_local(30,072) = - reac_rate_local(072) 
  reac_source_local(01,073) = - reac_rate_local(073) 
  reac_source_local(04,073) = + reac_rate_local(073) * 3.d0
  reac_source_local(30,073) = - reac_rate_local(073) 
  reac_source_local(01,074) = - reac_rate_local(074) 
  reac_source_local(02,074) = + reac_rate_local(074) 
  reac_source_local(04,074) = + reac_rate_local(074) 
  reac_source_local(35,074) = - reac_rate_local(074) 
  reac_source_local(01,075) = - reac_rate_local(075) 
  reac_source_local(04,075) = + reac_rate_local(075) 
  reac_source_local(06,075) = + reac_rate_local(075) 
  reac_source_local(36,075) = - reac_rate_local(075) 
  reac_source_local(01,076) = - reac_rate_local(076) 
  reac_source_local(02,076) = + reac_rate_local(076) 
  reac_source_local(04,076) = + reac_rate_local(076) * 2.d0
  reac_source_local(36,076) = - reac_rate_local(076) 
  reac_source_local(01,077) = - reac_rate_local(077) 
  reac_source_local(04,077) = + reac_rate_local(077) * 2.d0
  reac_source_local(06,077) = + reac_rate_local(077) 
  reac_source_local(37,077) = - reac_rate_local(077) 
  reac_source_local(01,078) = - reac_rate_local(078) 
  reac_source_local(04,078) = + reac_rate_local(078) 
  reac_source_local(07,078) = + reac_rate_local(078) 
  reac_source_local(37,078) = - reac_rate_local(078) 
  reac_source_local(01,079) = - reac_rate_local(079) 
  reac_source_local(04,079) = + reac_rate_local(079) * 2.d0
  reac_source_local(07,079) = + reac_rate_local(079) 
  reac_source_local(38,079) = - reac_rate_local(079) 
  reac_source_local(01,080) = - reac_rate_local(080) 
  reac_source_local(04,080) = + reac_rate_local(080) 
  reac_source_local(08,080) = + reac_rate_local(080) 
  reac_source_local(38,080) = - reac_rate_local(080) 
  reac_source_local(01,081) = - reac_rate_local(081) 
  reac_source_local(05,081) = + reac_rate_local(081) 
  reac_source_local(07,081) = + reac_rate_local(081) 
  reac_source_local(38,081) = - reac_rate_local(081) 
  reac_source_local(01,082) = - reac_rate_local(082) 
  reac_source_local(03,082) = + reac_rate_local(082) 
  reac_source_local(04,082) = + reac_rate_local(082) 
  reac_source_local(39,082) = - reac_rate_local(082) 
  reac_source_local(01,083) = - reac_rate_local(083) 
  reac_source_local(02,083) = + reac_rate_local(083) 
  reac_source_local(31,083) = - reac_rate_local(083) 
  reac_source_local(01,084) = - reac_rate_local(084) 
  reac_source_local(02,084) = + reac_rate_local(084) 
  reac_source_local(31,084) = - reac_rate_local(084) 
  reac_source_local(01,085) = - reac_rate_local(085) 
  reac_source_local(03,085) = + reac_rate_local(085) 
  reac_source_local(32,085) = - reac_rate_local(085) 
  reac_source_local(01,086) = - reac_rate_local(086) 
  reac_source_local(03,086) = + reac_rate_local(086) 
  reac_source_local(32,086) = - reac_rate_local(086) 
  reac_source_local(06,087) = + reac_rate_local(087) 
  reac_source_local(08,087) = - reac_rate_local(087) 
  reac_source_local(31,087) = - reac_rate_local(087) 
  reac_source_local(36,087) = + reac_rate_local(087) 
  reac_source_local(02,088) = + reac_rate_local(088) 
  reac_source_local(08,088) = - reac_rate_local(088) 
  reac_source_local(31,088) = - reac_rate_local(088) 
  reac_source_local(37,088) = + reac_rate_local(088) 
  reac_source_local(05,089) = + reac_rate_local(089) 
  reac_source_local(08,089) = - reac_rate_local(089) 
  reac_source_local(31,089) = - reac_rate_local(089) 
  reac_source_local(39,089) = + reac_rate_local(089) 
  reac_source_local(04,090) = + reac_rate_local(090) 
  reac_source_local(05,090) = - reac_rate_local(090) 
  reac_source_local(31,090) = - reac_rate_local(090) 
  reac_source_local(35,090) = + reac_rate_local(090) 
  reac_source_local(02,091) = - reac_rate_local(091) 
  reac_source_local(03,091) = + reac_rate_local(091) 
  reac_source_local(31,091) = + reac_rate_local(091) 
  reac_source_local(32,091) = - reac_rate_local(091) 
  reac_source_local(02,092) = + reac_rate_local(092) 
  reac_source_local(25,092) = - reac_rate_local(092) 
  reac_source_local(32,092) = - reac_rate_local(092) 
  reac_source_local(33,092) = + reac_rate_local(092) 
  reac_source_local(04,093) = + reac_rate_local(093) 
  reac_source_local(05,093) = - reac_rate_local(093) 
  reac_source_local(32,093) = - reac_rate_local(093) 
  reac_source_local(39,093) = + reac_rate_local(093) 
  reac_source_local(03,094) = + reac_rate_local(094) 
  reac_source_local(08,094) = - reac_rate_local(094) 
  reac_source_local(32,094) = - reac_rate_local(094) 
  reac_source_local(37,094) = + reac_rate_local(094) 
  reac_source_local(02,095) = - reac_rate_local(095) 
  reac_source_local(03,095) = + reac_rate_local(095) 
  reac_source_local(32,095) = + reac_rate_local(095) 
  reac_source_local(33,095) = - reac_rate_local(095) 
  reac_source_local(02,096) = - reac_rate_local(096) 
  reac_source_local(03,096) = + reac_rate_local(096) * 2.d0
  reac_source_local(31,096) = + reac_rate_local(096) 
  reac_source_local(34,096) = - reac_rate_local(096) 
  reac_source_local(03,097) = + reac_rate_local(097) 
  reac_source_local(32,097) = + reac_rate_local(097) 
  reac_source_local(34,097) = - reac_rate_local(097) 
  reac_source_local(04,098) = + reac_rate_local(098) 
  reac_source_local(08,098) = - reac_rate_local(098) 
  reac_source_local(28,098) = - reac_rate_local(098) 
  reac_source_local(37,098) = + reac_rate_local(098) 
  reac_source_local(04,099) = + reac_rate_local(099) 
  reac_source_local(06,099) = - reac_rate_local(099) 
  reac_source_local(28,099) = - reac_rate_local(099) 
  reac_source_local(35,099) = + reac_rate_local(099) 
  reac_source_local(04,100) = + reac_rate_local(100) 
  reac_source_local(07,100) = - reac_rate_local(100) 
  reac_source_local(28,100) = - reac_rate_local(100) 
  reac_source_local(36,100) = + reac_rate_local(100) 
  reac_source_local(04,101) = - reac_rate_local(101) 
  reac_source_local(28,101) = - reac_rate_local(101) 
  reac_source_local(29,101) = + reac_rate_local(101) 
  reac_source_local(04,102) = + reac_rate_local(102) 
  reac_source_local(05,102) = - reac_rate_local(102) 
  reac_source_local(28,102) = - reac_rate_local(102) 
  reac_source_local(29,102) = + reac_rate_local(102) 
  reac_source_local(04,103) = - reac_rate_local(103) 
  reac_source_local(05,103) = + reac_rate_local(103) 
  reac_source_local(28,103) = + reac_rate_local(103) 
  reac_source_local(29,103) = - reac_rate_local(103) 
  reac_source_local(04,104) = + reac_rate_local(104) 
  reac_source_local(05,104) = - reac_rate_local(104) 
  reac_source_local(29,104) = - reac_rate_local(104) 
  reac_source_local(30,104) = + reac_rate_local(104) 
  reac_source_local(05,105) = + reac_rate_local(105) 
  reac_source_local(08,105) = - reac_rate_local(105) 
  reac_source_local(29,105) = - reac_rate_local(105) 
  reac_source_local(37,105) = + reac_rate_local(105) 
  reac_source_local(03,106) = - reac_rate_local(106) 
  reac_source_local(04,106) = + reac_rate_local(106) 
  reac_source_local(29,106) = - reac_rate_local(106) 
  reac_source_local(39,106) = + reac_rate_local(106) 
  reac_source_local(04,107) = + reac_rate_local(107) 
  reac_source_local(05,107) = - reac_rate_local(107) 
  reac_source_local(35,107) = - reac_rate_local(107) 
  reac_source_local(36,107) = + reac_rate_local(107) 
  reac_source_local(02,108) = + reac_rate_local(108) 
  reac_source_local(05,108) = - reac_rate_local(108) 
  reac_source_local(30,108) = + reac_rate_local(108) 
  reac_source_local(35,108) = - reac_rate_local(108) 
  reac_source_local(06,109) = + reac_rate_local(109) 
  reac_source_local(08,109) = - reac_rate_local(109) 
  reac_source_local(35,109) = - reac_rate_local(109) 
  reac_source_local(37,109) = + reac_rate_local(109) 
  reac_source_local(02,110) = + reac_rate_local(110) 
  reac_source_local(08,110) = - reac_rate_local(110) 
  reac_source_local(35,110) = - reac_rate_local(110) 
  reac_source_local(38,110) = + reac_rate_local(110) 
  reac_source_local(02,111) = + reac_rate_local(111) 
  reac_source_local(03,111) = - reac_rate_local(111) 
  reac_source_local(35,111) = - reac_rate_local(111) 
  reac_source_local(39,111) = + reac_rate_local(111) 
  reac_source_local(07,112) = + reac_rate_local(112) 
  reac_source_local(08,112) = - reac_rate_local(112) 
  reac_source_local(36,112) = - reac_rate_local(112) 
  reac_source_local(37,112) = + reac_rate_local(112) 
  reac_source_local(06,113) = + reac_rate_local(113) 
  reac_source_local(08,113) = - reac_rate_local(113) 
  reac_source_local(36,113) = - reac_rate_local(113) 
  reac_source_local(38,113) = + reac_rate_local(113) 
  reac_source_local(04,114) = + reac_rate_local(114) 
  reac_source_local(05,114) = - reac_rate_local(114) 
  reac_source_local(36,114) = - reac_rate_local(114) 
  reac_source_local(37,114) = + reac_rate_local(114) 
  reac_source_local(07,115) = + reac_rate_local(115) 
  reac_source_local(08,115) = - reac_rate_local(115) 
  reac_source_local(37,115) = - reac_rate_local(115) 
  reac_source_local(38,115) = + reac_rate_local(115) 
  reac_source_local(03,116) = + reac_rate_local(116) 
  reac_source_local(08,116) = - reac_rate_local(116) 
  reac_source_local(38,116) = + reac_rate_local(116) 
  reac_source_local(39,116) = - reac_rate_local(116) 
  reac_source_local(02,117) = + reac_rate_local(117) * 2.d0
  reac_source_local(03,117) = - reac_rate_local(117) 
  reac_source_local(02,118) = + reac_rate_local(118) 
  reac_source_local(03,118) = - reac_rate_local(118) 
  reac_source_local(04,118) = - reac_rate_local(118) 
  reac_source_local(06,118) = + reac_rate_local(118) 
  reac_source_local(04,119) = + reac_rate_local(119) * 2.d0
  reac_source_local(05,119) = - reac_rate_local(119) 
  reac_source_local(02,120) = + reac_rate_local(120) 
  reac_source_local(13,120) = - reac_rate_local(120) 
  reac_source_local(02,121) = + reac_rate_local(121) 
  reac_source_local(13,121) = - reac_rate_local(121) 
  reac_source_local(04,122) = + reac_rate_local(122) 
  reac_source_local(05,122) = - reac_rate_local(122) 
  reac_source_local(06,122) = + reac_rate_local(122) 
  reac_source_local(13,122) = - reac_rate_local(122) 
  reac_source_local(06,123) = + reac_rate_local(123) 
  reac_source_local(07,123) = + reac_rate_local(123) 
  reac_source_local(08,123) = - reac_rate_local(123) 
  reac_source_local(13,123) = - reac_rate_local(123) 
  reac_source_local(02,124) = + reac_rate_local(124) 
  reac_source_local(14,124) = - reac_rate_local(124) 
  reac_source_local(13,125) = + reac_rate_local(125) 
  reac_source_local(14,125) = - reac_rate_local(125) 
  reac_source_local(04,126) = + reac_rate_local(126) 
  reac_source_local(05,126) = - reac_rate_local(126) 
  reac_source_local(06,126) = + reac_rate_local(126) 
  reac_source_local(14,126) = - reac_rate_local(126) 
  reac_source_local(03,127) = + reac_rate_local(127) 
  reac_source_local(04,127) = + reac_rate_local(127) * 2.d0
  reac_source_local(05,127) = - reac_rate_local(127) 
  reac_source_local(23,127) = - reac_rate_local(127) 
  reac_source_local(23,128) = - reac_rate_local(128) 
  reac_source_local(24,128) = + reac_rate_local(128) 
  reac_source_local(03,129) = + reac_rate_local(129) 
  reac_source_local(23,129) = - reac_rate_local(129) 
  reac_source_local(03,130) = + reac_rate_local(130) 
  reac_source_local(23,130) = - reac_rate_local(130) 
  reac_source_local(03,131) = + reac_rate_local(131) 
  reac_source_local(23,131) = - reac_rate_local(131) 
  reac_source_local(01,132) = + reac_rate_local(132) 
  reac_source_local(03,132) = + reac_rate_local(132) 
  reac_source_local(23,132) = - reac_rate_local(132) * 2.d0
  reac_source_local(32,132) = + reac_rate_local(132) 
  reac_source_local(01,133) = + reac_rate_local(133) 
  reac_source_local(23,133) = - reac_rate_local(133) * 2.d0
  reac_source_local(34,133) = + reac_rate_local(133) 
  reac_source_local(02,134) = + reac_rate_local(134) 
  reac_source_local(04,134) = - reac_rate_local(134) 
  reac_source_local(06,134) = + reac_rate_local(134) 
  reac_source_local(23,134) = - reac_rate_local(134) 
  reac_source_local(23,135) = - reac_rate_local(135) 
  reac_source_local(26,135) = + reac_rate_local(135) 
  reac_source_local(01,136) = + reac_rate_local(136) 
  reac_source_local(23,136) = - reac_rate_local(136) 
  reac_source_local(25,136) = - reac_rate_local(136) 
  reac_source_local(34,136) = + reac_rate_local(136) 
  reac_source_local(03,137) = + reac_rate_local(137) 
  reac_source_local(25,137) = - reac_rate_local(137) 
  reac_source_local(02,138) = - reac_rate_local(138) 
  reac_source_local(03,138) = + reac_rate_local(138) 
  reac_source_local(14,138) = + reac_rate_local(138) 
  reac_source_local(25,138) = - reac_rate_local(138) 
  reac_source_local(03,139) = + reac_rate_local(139) 
  reac_source_local(25,139) = - reac_rate_local(139) 
  reac_source_local(03,140) = + reac_rate_local(140) 
  reac_source_local(24,140) = + reac_rate_local(140) 
  reac_source_local(25,140) = - reac_rate_local(140) * 2.d0
  reac_source_local(03,141) = + reac_rate_local(141) 
  reac_source_local(25,141) = - reac_rate_local(141) * 2.d0
  reac_source_local(26,141) = + reac_rate_local(141) 
  reac_source_local(03,142) = + reac_rate_local(142) 
  reac_source_local(25,142) = - reac_rate_local(142) 
  reac_source_local(03,143) = + reac_rate_local(143) 
  reac_source_local(25,143) = - reac_rate_local(143) 
  reac_source_local(03,144) = + reac_rate_local(144) 
  reac_source_local(04,144) = + reac_rate_local(144) * 2.d0
  reac_source_local(05,144) = - reac_rate_local(144) 
  reac_source_local(25,144) = - reac_rate_local(144) 
  reac_source_local(03,145) = + reac_rate_local(145) 
  reac_source_local(25,145) = - reac_rate_local(145) 
  reac_source_local(01,146) = + reac_rate_local(146) 
  reac_source_local(03,146) = + reac_rate_local(146) 
  reac_source_local(23,146) = - reac_rate_local(146) 
  reac_source_local(25,146) = - reac_rate_local(146) 
  reac_source_local(32,146) = + reac_rate_local(146) 
  reac_source_local(01,147) = + reac_rate_local(147) 
  reac_source_local(23,147) = - reac_rate_local(147) 
  reac_source_local(25,147) = - reac_rate_local(147) 
  reac_source_local(34,147) = + reac_rate_local(147) 
  reac_source_local(03,148) = + reac_rate_local(148) 
  reac_source_local(20,148) = - reac_rate_local(148) 
  reac_source_local(24,148) = + reac_rate_local(148) 
  reac_source_local(25,148) = - reac_rate_local(148) 
  reac_source_local(15,149) = + reac_rate_local(149) 
  reac_source_local(21,149) = - reac_rate_local(149) 
  reac_source_local(24,149) = + reac_rate_local(149) 
  reac_source_local(25,149) = - reac_rate_local(149) 
  reac_source_local(16,150) = + reac_rate_local(150) 
  reac_source_local(22,150) = - reac_rate_local(150) 
  reac_source_local(24,150) = + reac_rate_local(150) 
  reac_source_local(25,150) = - reac_rate_local(150) 
  reac_source_local(02,151) = + reac_rate_local(151) * 2.d0
  reac_source_local(03,151) = + reac_rate_local(151) 
  reac_source_local(25,151) = - reac_rate_local(151) * 2.d0
  reac_source_local(03,152) = + reac_rate_local(152) 
  reac_source_local(04,152) = + reac_rate_local(152) 
  reac_source_local(07,152) = + reac_rate_local(152) 
  reac_source_local(08,152) = - reac_rate_local(152) 
  reac_source_local(25,152) = - reac_rate_local(152) 
  reac_source_local(02,153) = + reac_rate_local(153) 
  reac_source_local(04,153) = - reac_rate_local(153) 
  reac_source_local(06,153) = + reac_rate_local(153) 
  reac_source_local(25,153) = - reac_rate_local(153) 
  reac_source_local(24,154) = - reac_rate_local(154) 
  reac_source_local(25,154) = + reac_rate_local(154) 
  reac_source_local(03,155) = + reac_rate_local(155) 
  reac_source_local(24,155) = - reac_rate_local(155) 
  reac_source_local(24,156) = - reac_rate_local(156) 
  reac_source_local(25,156) = + reac_rate_local(156) 
  reac_source_local(03,157) = - reac_rate_local(157) 
  reac_source_local(20,157) = + reac_rate_local(157) 
  reac_source_local(24,157) = - reac_rate_local(157) 
  reac_source_local(25,157) = + reac_rate_local(157) 
  reac_source_local(15,158) = - reac_rate_local(158) 
  reac_source_local(21,158) = + reac_rate_local(158) 
  reac_source_local(24,158) = - reac_rate_local(158) 
  reac_source_local(25,158) = + reac_rate_local(158) 
  reac_source_local(16,159) = - reac_rate_local(159) 
  reac_source_local(22,159) = + reac_rate_local(159) 
  reac_source_local(24,159) = - reac_rate_local(159) 
  reac_source_local(25,159) = + reac_rate_local(159) 
  reac_source_local(02,160) = + reac_rate_local(160) 
  reac_source_local(04,160) = - reac_rate_local(160) 
  reac_source_local(06,160) = + reac_rate_local(160) 
  reac_source_local(24,160) = - reac_rate_local(160) 
  reac_source_local(23,161) = + reac_rate_local(161) 
  reac_source_local(24,161) = - reac_rate_local(161) 
  reac_source_local(24,162) = - reac_rate_local(162) 
  reac_source_local(25,162) = + reac_rate_local(162) 
  reac_source_local(24,163) = - reac_rate_local(163) 
  reac_source_local(26,163) = + reac_rate_local(163) 
  reac_source_local(03,164) = + reac_rate_local(164) 
  reac_source_local(24,164) = - reac_rate_local(164) 
  reac_source_local(25,164) = - reac_rate_local(164) 
  reac_source_local(26,164) = + reac_rate_local(164) 
  reac_source_local(23,165) = + reac_rate_local(165) 
  reac_source_local(26,165) = - reac_rate_local(165) 
  reac_source_local(24,166) = + reac_rate_local(166) 
  reac_source_local(26,166) = - reac_rate_local(166) 
  reac_source_local(03,167) = - reac_rate_local(167) 
  reac_source_local(24,167) = + reac_rate_local(167) 
  reac_source_local(25,167) = + reac_rate_local(167) 
  reac_source_local(26,167) = - reac_rate_local(167) 
  reac_source_local(03,168) = + reac_rate_local(168) 
  reac_source_local(26,168) = - reac_rate_local(168) 
  reac_source_local(24,169) = + reac_rate_local(169) 
  reac_source_local(26,169) = - reac_rate_local(169) 
  reac_source_local(02,170) = + reac_rate_local(170) 
  reac_source_local(04,170) = - reac_rate_local(170) 
  reac_source_local(06,170) = + reac_rate_local(170) 
  reac_source_local(26,170) = - reac_rate_local(170) 
  reac_source_local(02,171) = - reac_rate_local(171) 
  reac_source_local(03,171) = + reac_rate_local(171) 
  reac_source_local(04,171) = + reac_rate_local(171) * 2.d0
  reac_source_local(07,171) = - reac_rate_local(171) 
  reac_source_local(02,172) = - reac_rate_local(172) 
  reac_source_local(03,172) = + reac_rate_local(172) 
  reac_source_local(05,172) = + reac_rate_local(172) 
  reac_source_local(07,172) = - reac_rate_local(172) 
  reac_source_local(02,173) = + reac_rate_local(173) 
  reac_source_local(04,173) = + reac_rate_local(173) 
  reac_source_local(06,173) = - reac_rate_local(173) 
  reac_source_local(02,174) = - reac_rate_local(174) 
  reac_source_local(03,174) = + reac_rate_local(174) 
  reac_source_local(04,174) = + reac_rate_local(174) 
  reac_source_local(06,174) = - reac_rate_local(174) 
  reac_source_local(02,175) = - reac_rate_local(175) 
  reac_source_local(04,175) = + reac_rate_local(175) 
  reac_source_local(06,175) = + reac_rate_local(175) 
  reac_source_local(12,175) = - reac_rate_local(175) 
  reac_source_local(02,176) = - reac_rate_local(176) 
  reac_source_local(04,176) = + reac_rate_local(176) 
  reac_source_local(06,176) = + reac_rate_local(176) 
  reac_source_local(09,176) = - reac_rate_local(176) 
  reac_source_local(02,177) = - reac_rate_local(177) 
  reac_source_local(04,177) = + reac_rate_local(177) 
  reac_source_local(06,177) = + reac_rate_local(177) 
  reac_source_local(10,177) = - reac_rate_local(177) 
  reac_source_local(02,178) = - reac_rate_local(178) 
  reac_source_local(04,178) = + reac_rate_local(178) 
  reac_source_local(06,178) = + reac_rate_local(178) 
  reac_source_local(11,178) = - reac_rate_local(178) 
  reac_source_local(01,179) = + reac_rate_local(179) 
  reac_source_local(02,179) = - reac_rate_local(179) * 2.d0
  reac_source_local(32,179) = + reac_rate_local(179) 
  reac_source_local(02,180) = + reac_rate_local(180) 
  reac_source_local(04,180) = - reac_rate_local(180) 
  reac_source_local(05,180) = + reac_rate_local(180) 
  reac_source_local(06,180) = - reac_rate_local(180) 
  reac_source_local(04,181) = - reac_rate_local(181) 
  reac_source_local(05,181) = + reac_rate_local(181) 
  reac_source_local(06,181) = + reac_rate_local(181) 
  reac_source_local(07,181) = - reac_rate_local(181) 
  reac_source_local(04,182) = - reac_rate_local(182) 
  reac_source_local(05,182) = + reac_rate_local(182) 
  reac_source_local(07,182) = + reac_rate_local(182) 
  reac_source_local(08,182) = - reac_rate_local(182) 
  reac_source_local(04,183) = + reac_rate_local(183) 
  reac_source_local(05,183) = - reac_rate_local(183) 
  reac_source_local(07,183) = - reac_rate_local(183) 
  reac_source_local(08,183) = + reac_rate_local(183) 
  reac_source_local(04,184) = + reac_rate_local(184) 
  reac_source_local(05,184) = - reac_rate_local(184) 
  reac_source_local(06,184) = - reac_rate_local(184) 
  reac_source_local(07,184) = + reac_rate_local(184) 
  reac_source_local(04,185) = + reac_rate_local(185) * 2.d0
  reac_source_local(05,185) = - reac_rate_local(185) 
  reac_source_local(04,186) = + reac_rate_local(186) * 2.d0
  reac_source_local(05,186) = - reac_rate_local(186) 
  reac_source_local(04,187) = + reac_rate_local(187) * 2.d0
  reac_source_local(05,187) = - reac_rate_local(187) 
  reac_source_local(02,188) = + reac_rate_local(188) 
  reac_source_local(06,188) = - reac_rate_local(188) * 2.d0
  reac_source_local(07,188) = + reac_rate_local(188) 
  reac_source_local(02,189) = + reac_rate_local(189) 
  reac_source_local(06,189) = - reac_rate_local(189) 
  reac_source_local(07,189) = - reac_rate_local(189) 
  reac_source_local(08,189) = + reac_rate_local(189) 
  reac_source_local(03,190) = + reac_rate_local(190) 
  reac_source_local(05,190) = + reac_rate_local(190) 
  reac_source_local(06,190) = - reac_rate_local(190) * 2.d0
  reac_source_local(03,191) = + reac_rate_local(191) 
  reac_source_local(04,191) = + reac_rate_local(191) * 2.d0
  reac_source_local(06,191) = - reac_rate_local(191) * 2.d0
  reac_source_local(02,192) = + reac_rate_local(192) 
  reac_source_local(04,192) = + reac_rate_local(192) 
  reac_source_local(06,192) = - reac_rate_local(192) 
  reac_source_local(02,193) = - reac_rate_local(193) 
  reac_source_local(06,193) = + reac_rate_local(193) * 2.d0
  reac_source_local(07,193) = - reac_rate_local(193) 
  reac_source_local(06,194) = + reac_rate_local(194) 
  reac_source_local(07,194) = - reac_rate_local(194) * 2.d0
  reac_source_local(08,194) = + reac_rate_local(194) 
  reac_source_local(04,195) = + reac_rate_local(195) 
  reac_source_local(06,195) = + reac_rate_local(195) 
  reac_source_local(07,195) = - reac_rate_local(195) 
  reac_source_local(04,196) = + reac_rate_local(196) 
  reac_source_local(07,196) = - reac_rate_local(196) 
  reac_source_local(08,196) = + reac_rate_local(196) 
  reac_source_local(09,196) = - reac_rate_local(196) 
  reac_source_local(04,197) = + reac_rate_local(197) 
  reac_source_local(07,197) = - reac_rate_local(197) 
  reac_source_local(08,197) = + reac_rate_local(197) 
  reac_source_local(10,197) = - reac_rate_local(197) 
  reac_source_local(04,198) = + reac_rate_local(198) 
  reac_source_local(07,198) = - reac_rate_local(198) 
  reac_source_local(08,198) = + reac_rate_local(198) 
  reac_source_local(11,198) = - reac_rate_local(198) 
  reac_source_local(06,199) = - reac_rate_local(199) 
  reac_source_local(07,199) = + reac_rate_local(199) * 2.d0
  reac_source_local(08,199) = - reac_rate_local(199) 
  reac_source_local(04,200) = + reac_rate_local(200) 
  reac_source_local(07,200) = + reac_rate_local(200) 
  reac_source_local(08,200) = - reac_rate_local(200) 
  reac_source_local(05,201) = + reac_rate_local(201) 
  reac_source_local(06,201) = + reac_rate_local(201) 
  reac_source_local(08,201) = - reac_rate_local(201) 
  reac_source_local(02,202) = - reac_rate_local(202) * 2.d0
  reac_source_local(03,202) = + reac_rate_local(202) 
  reac_source_local(02,203) = - reac_rate_local(203) * 2.d0
  reac_source_local(25,203) = + reac_rate_local(203) 
  reac_source_local(02,204) = - reac_rate_local(204) * 2.d0
  reac_source_local(25,204) = + reac_rate_local(204) 
  reac_source_local(02,205) = - reac_rate_local(205) * 2.d0
  reac_source_local(24,205) = + reac_rate_local(205) 
  reac_source_local(02,206) = - reac_rate_local(206) * 2.d0
  reac_source_local(24,206) = + reac_rate_local(206) 
  reac_source_local(02,207) = - reac_rate_local(207) * 2.d0
  reac_source_local(24,207) = + reac_rate_local(207) 
  reac_source_local(02,208) = - reac_rate_local(208) * 2.d0
  reac_source_local(24,208) = + reac_rate_local(208) 
  reac_source_local(02,209) = - reac_rate_local(209) * 2.d0
  reac_source_local(03,209) = + reac_rate_local(209) 
  reac_source_local(02,210) = - reac_rate_local(210) * 2.d0
  reac_source_local(25,210) = + reac_rate_local(210) 
  reac_source_local(02,211) = - reac_rate_local(211) * 2.d0
  reac_source_local(25,211) = + reac_rate_local(211) 
  reac_source_local(02,212) = - reac_rate_local(212) 
  reac_source_local(05,212) = - reac_rate_local(212) 
  reac_source_local(07,212) = + reac_rate_local(212) 
  reac_source_local(02,213) = - reac_rate_local(213) 
  reac_source_local(05,213) = - reac_rate_local(213) 
  reac_source_local(07,213) = + reac_rate_local(213) 
  reac_source_local(04,214) = - reac_rate_local(214) * 2.d0
  reac_source_local(05,214) = + reac_rate_local(214) 
  reac_source_local(04,215) = - reac_rate_local(215) * 2.d0
  reac_source_local(05,215) = + reac_rate_local(215) 
  reac_source_local(02,216) = - reac_rate_local(216) 
  reac_source_local(04,216) = - reac_rate_local(216) 
  reac_source_local(06,216) = + reac_rate_local(216) 
  reac_source_local(02,217) = - reac_rate_local(217) 
  reac_source_local(04,217) = - reac_rate_local(217) 
  reac_source_local(06,217) = + reac_rate_local(217) 
  reac_source_local(04,218) = - reac_rate_local(218) 
  reac_source_local(06,218) = - reac_rate_local(218) 
  reac_source_local(07,218) = + reac_rate_local(218) 
  reac_source_local(04,219) = - reac_rate_local(219) 
  reac_source_local(06,219) = - reac_rate_local(219) 
  reac_source_local(07,219) = + reac_rate_local(219) 
  reac_source_local(04,220) = - reac_rate_local(220) 
  reac_source_local(07,220) = - reac_rate_local(220) 
  reac_source_local(08,220) = + reac_rate_local(220) 
  reac_source_local(04,221) = - reac_rate_local(221) 
  reac_source_local(07,221) = - reac_rate_local(221) 
  reac_source_local(08,221) = + reac_rate_local(221) 
  reac_source_local(05,222) = - reac_rate_local(222) 
  reac_source_local(06,222) = - reac_rate_local(222) 
  reac_source_local(08,222) = + reac_rate_local(222) 
  reac_source_local(05,223) = - reac_rate_local(223) 
  reac_source_local(06,223) = - reac_rate_local(223) 
  reac_source_local(08,223) = + reac_rate_local(223) 
  reac_source_local(03,224) = + reac_rate_local(224) 
  reac_source_local(25,224) = - reac_rate_local(224) 
  reac_source_local(24,225) = - reac_rate_local(225) 
  reac_source_local(25,225) = + reac_rate_local(225) 
  reac_source_local(03,226) = + reac_rate_local(226) 
  reac_source_local(23,226) = - reac_rate_local(226) 
  reac_source_local(24,227) = + reac_rate_local(227) 
  reac_source_local(26,227) = - reac_rate_local(227) 
  reac_source_local(13,228) = + reac_rate_local(228) 
  reac_source_local(14,228) = - reac_rate_local(228) 
  reac_source_local(02,229) = + reac_rate_local(229) 
  reac_source_local(13,229) = - reac_rate_local(229) 
  reac_source_local(02,230) = + reac_rate_local(230) 
  reac_source_local(14,230) = - reac_rate_local(230) 
  reac_source_local(02,231) = - reac_rate_local(231) 
  reac_source_local(32,231) = - reac_rate_local(231) 
  reac_source_local(33,231) = + reac_rate_local(231) 
  reac_source_local(03,232) = - reac_rate_local(232) 
  reac_source_local(32,232) = - reac_rate_local(232) 
  reac_source_local(34,232) = + reac_rate_local(232) 
  reac_source_local(02,233) = - reac_rate_local(233) 
  reac_source_local(31,233) = - reac_rate_local(233) 
  reac_source_local(32,233) = + reac_rate_local(233) 
  reac_source_local(03,234) = - reac_rate_local(234) 
  reac_source_local(31,234) = - reac_rate_local(234) 
  reac_source_local(33,234) = + reac_rate_local(234) 
  reac_source_local(04,235) = + reac_rate_local(235) * 3.d0
  reac_source_local(27,235) = - reac_rate_local(235) 
  reac_source_local(29,235) = - reac_rate_local(235) 
  reac_source_local(04,236) = + reac_rate_local(236) * 2.d0
  reac_source_local(05,236) = + reac_rate_local(236) 
  reac_source_local(27,236) = - reac_rate_local(236) 
  reac_source_local(30,236) = - reac_rate_local(236) 
  reac_source_local(03,237) = + reac_rate_local(237) 
  reac_source_local(04,237) = + reac_rate_local(237) 
  reac_source_local(27,237) = - reac_rate_local(237) 
  reac_source_local(32,237) = - reac_rate_local(237) 
  reac_source_local(03,238) = + reac_rate_local(238) * 2.d0
  reac_source_local(04,238) = + reac_rate_local(238) 
  reac_source_local(27,238) = - reac_rate_local(238) 
  reac_source_local(34,238) = - reac_rate_local(238) 
  reac_source_local(03,239) = + reac_rate_local(239) 
  reac_source_local(05,239) = + reac_rate_local(239) 
  reac_source_local(27,239) = - reac_rate_local(239) 
  reac_source_local(39,239) = - reac_rate_local(239) 
  reac_source_local(01,240) = + reac_rate_local(240) 
  reac_source_local(04,240) = - reac_rate_local(240) 
  reac_source_local(05,240) = + reac_rate_local(240) 
  reac_source_local(27,240) = - reac_rate_local(240) 
  reac_source_local(01,241) = + reac_rate_local(241) 
  reac_source_local(04,241) = + reac_rate_local(241) 
  reac_source_local(27,241) = - reac_rate_local(241) 
  reac_source_local(04,242) = + reac_rate_local(242) 
  reac_source_local(08,242) = + reac_rate_local(242) 
  reac_source_local(27,242) = - reac_rate_local(242) 
  reac_source_local(37,242) = - reac_rate_local(242) 
  reac_source_local(04,243) = + reac_rate_local(243) * 2.d0
  reac_source_local(08,243) = + reac_rate_local(243) 
  reac_source_local(27,243) = - reac_rate_local(243) 
  reac_source_local(38,243) = - reac_rate_local(243) 
  reac_source_local(01,244) = - reac_rate_local(244) 
  reac_source_local(04,244) = - reac_rate_local(244) 
  reac_source_local(27,244) = + reac_rate_local(244) 
  reac_source_local(01,245) = - reac_rate_local(245) 
  reac_source_local(27,245) = + reac_rate_local(245) 
  reac_source_local(28,245) = + reac_rate_local(245) 
  reac_source_local(29,245) = - reac_rate_local(245) 
  reac_source_local(04,246) = + reac_rate_local(246) * 2.d0
  reac_source_local(27,246) = - reac_rate_local(246) 
  reac_source_local(28,246) = - reac_rate_local(246) 
  reac_source_local(04,247) = + reac_rate_local(247) 
  reac_source_local(05,247) = + reac_rate_local(247) 
  reac_source_local(27,247) = - reac_rate_local(247) 
  reac_source_local(29,247) = - reac_rate_local(247) 
  reac_source_local(04,248) = + reac_rate_local(248) * 2.d0
  reac_source_local(05,248) = + reac_rate_local(248) 
  reac_source_local(27,248) = - reac_rate_local(248) 
  reac_source_local(30,248) = - reac_rate_local(248) 
  reac_source_local(04,249) = + reac_rate_local(249) 
  reac_source_local(05,249) = + reac_rate_local(249) 
  reac_source_local(27,249) = - reac_rate_local(249) 
  reac_source_local(29,249) = - reac_rate_local(249) 
  reac_source_local(04,250) = + reac_rate_local(250) 
  reac_source_local(05,250) = + reac_rate_local(250) 
  reac_source_local(27,250) = - reac_rate_local(250) 
  reac_source_local(29,250) = - reac_rate_local(250) 
  reac_source_local(04,251) = + reac_rate_local(251) 
  reac_source_local(05,251) = + reac_rate_local(251) 
  reac_source_local(27,251) = - reac_rate_local(251) 
  reac_source_local(29,251) = - reac_rate_local(251) 
  reac_source_local(04,252) = + reac_rate_local(252) 
  reac_source_local(05,252) = + reac_rate_local(252) 
  reac_source_local(27,252) = - reac_rate_local(252) 
  reac_source_local(29,252) = - reac_rate_local(252) 
  reac_source_local(05,253) = + reac_rate_local(253) * 2.d0
  reac_source_local(27,253) = - reac_rate_local(253) 
  reac_source_local(30,253) = - reac_rate_local(253) 
  reac_source_local(05,254) = + reac_rate_local(254) * 2.d0
  reac_source_local(27,254) = - reac_rate_local(254) 
  reac_source_local(30,254) = - reac_rate_local(254) 
  reac_source_local(05,255) = + reac_rate_local(255) * 2.d0
  reac_source_local(27,255) = - reac_rate_local(255) 
  reac_source_local(30,255) = - reac_rate_local(255) 
  reac_source_local(05,256) = + reac_rate_local(256) * 2.d0
  reac_source_local(27,256) = - reac_rate_local(256) 
  reac_source_local(30,256) = - reac_rate_local(256) 
  reac_source_local(03,257) = + reac_rate_local(257) 
  reac_source_local(04,257) = + reac_rate_local(257) 
  reac_source_local(27,257) = - reac_rate_local(257) 
  reac_source_local(32,257) = - reac_rate_local(257) 
  reac_source_local(03,258) = + reac_rate_local(258) 
  reac_source_local(04,258) = + reac_rate_local(258) 
  reac_source_local(27,258) = - reac_rate_local(258) 
  reac_source_local(32,258) = - reac_rate_local(258) 
  reac_source_local(03,259) = + reac_rate_local(259) 
  reac_source_local(04,259) = + reac_rate_local(259) 
  reac_source_local(27,259) = - reac_rate_local(259) 
  reac_source_local(32,259) = - reac_rate_local(259) 
  reac_source_local(03,260) = + reac_rate_local(260) 
  reac_source_local(04,260) = + reac_rate_local(260) 
  reac_source_local(27,260) = - reac_rate_local(260) 
  reac_source_local(32,260) = - reac_rate_local(260) 
  reac_source_local(03,261) = + reac_rate_local(261) * 2.d0
  reac_source_local(04,261) = + reac_rate_local(261) 
  reac_source_local(27,261) = - reac_rate_local(261) 
  reac_source_local(34,261) = - reac_rate_local(261) 
  reac_source_local(03,262) = + reac_rate_local(262) * 2.d0
  reac_source_local(04,262) = + reac_rate_local(262) 
  reac_source_local(27,262) = - reac_rate_local(262) 
  reac_source_local(34,262) = - reac_rate_local(262) 
  reac_source_local(03,263) = + reac_rate_local(263) * 2.d0
  reac_source_local(04,263) = + reac_rate_local(263) 
  reac_source_local(27,263) = - reac_rate_local(263) 
  reac_source_local(34,263) = - reac_rate_local(263) 
  reac_source_local(03,264) = + reac_rate_local(264) * 2.d0
  reac_source_local(04,264) = + reac_rate_local(264) 
  reac_source_local(27,264) = - reac_rate_local(264) 
  reac_source_local(34,264) = - reac_rate_local(264) 
  reac_source_local(03,265) = + reac_rate_local(265) 
  reac_source_local(05,265) = + reac_rate_local(265) 
  reac_source_local(27,265) = - reac_rate_local(265) 
  reac_source_local(39,265) = - reac_rate_local(265) 
  reac_source_local(03,266) = + reac_rate_local(266) 
  reac_source_local(05,266) = + reac_rate_local(266) 
  reac_source_local(27,266) = - reac_rate_local(266) 
  reac_source_local(39,266) = - reac_rate_local(266) 
  reac_source_local(03,267) = + reac_rate_local(267) 
  reac_source_local(05,267) = + reac_rate_local(267) 
  reac_source_local(27,267) = - reac_rate_local(267) 
  reac_source_local(39,267) = - reac_rate_local(267) 
  reac_source_local(03,268) = + reac_rate_local(268) 
  reac_source_local(05,268) = + reac_rate_local(268) 
  reac_source_local(27,268) = - reac_rate_local(268) 
  reac_source_local(39,268) = - reac_rate_local(268) 
  reac_source_local(03,269) = + reac_rate_local(269) 
  reac_source_local(15,269) = - reac_rate_local(269) 
  reac_source_local(15,270) = + reac_rate_local(270) 
  reac_source_local(16,270) = - reac_rate_local(270) 
  reac_source_local(16,271) = + reac_rate_local(271) 
  reac_source_local(17,271) = - reac_rate_local(271) 
  reac_source_local(17,272) = + reac_rate_local(272) 
  reac_source_local(18,272) = - reac_rate_local(272) 
  reac_source_local(18,273) = + reac_rate_local(273) 
  reac_source_local(19,273) = - reac_rate_local(273) 
  reac_source_local(19,274) = + reac_rate_local(274) 
  reac_source_local(20,274) = - reac_rate_local(274) 
  reac_source_local(20,275) = + reac_rate_local(275) 
  reac_source_local(21,275) = - reac_rate_local(275) 
  reac_source_local(21,276) = + reac_rate_local(276) 
  reac_source_local(22,276) = - reac_rate_local(276) 
  reac_source_local(03,277) = + reac_rate_local(277) 
  reac_source_local(15,277) = - reac_rate_local(277) 
  reac_source_local(15,278) = + reac_rate_local(278) 
  reac_source_local(16,278) = - reac_rate_local(278) 
  reac_source_local(16,279) = + reac_rate_local(279) 
  reac_source_local(17,279) = - reac_rate_local(279) 
  reac_source_local(17,280) = + reac_rate_local(280) 
  reac_source_local(18,280) = - reac_rate_local(280) 
  reac_source_local(18,281) = + reac_rate_local(281) 
  reac_source_local(19,281) = - reac_rate_local(281) 
  reac_source_local(19,282) = + reac_rate_local(282) 
  reac_source_local(20,282) = - reac_rate_local(282) 
  reac_source_local(20,283) = + reac_rate_local(283) 
  reac_source_local(21,283) = - reac_rate_local(283) 
  reac_source_local(21,284) = + reac_rate_local(284) 
  reac_source_local(22,284) = - reac_rate_local(284) 
  reac_source_local(03,285) = + reac_rate_local(285) 
  reac_source_local(15,285) = - reac_rate_local(285) 
  reac_source_local(15,286) = + reac_rate_local(286) 
  reac_source_local(16,286) = - reac_rate_local(286) 
  reac_source_local(16,287) = + reac_rate_local(287) 
  reac_source_local(17,287) = - reac_rate_local(287) 
  reac_source_local(17,288) = + reac_rate_local(288) 
  reac_source_local(18,288) = - reac_rate_local(288) 
  reac_source_local(18,289) = + reac_rate_local(289) 
  reac_source_local(19,289) = - reac_rate_local(289) 
  reac_source_local(19,290) = + reac_rate_local(290) 
  reac_source_local(20,290) = - reac_rate_local(290) 
  reac_source_local(20,291) = + reac_rate_local(291) 
  reac_source_local(21,291) = - reac_rate_local(291) 
  reac_source_local(21,292) = + reac_rate_local(292) 
  reac_source_local(22,292) = - reac_rate_local(292) 
  reac_source_local(03,293) = + reac_rate_local(293) 
  reac_source_local(15,293) = - reac_rate_local(293) 
  reac_source_local(15,294) = + reac_rate_local(294) 
  reac_source_local(16,294) = - reac_rate_local(294) 
  reac_source_local(16,295) = + reac_rate_local(295) 
  reac_source_local(17,295) = - reac_rate_local(295) 
  reac_source_local(17,296) = + reac_rate_local(296) 
  reac_source_local(18,296) = - reac_rate_local(296) 
  reac_source_local(18,297) = + reac_rate_local(297) 
  reac_source_local(19,297) = - reac_rate_local(297) 
  reac_source_local(19,298) = + reac_rate_local(298) 
  reac_source_local(20,298) = - reac_rate_local(298) 
  reac_source_local(20,299) = + reac_rate_local(299) 
  reac_source_local(21,299) = - reac_rate_local(299) 
  reac_source_local(21,300) = + reac_rate_local(300) 
  reac_source_local(22,300) = - reac_rate_local(300) 
  reac_source_local(05,301) = + reac_rate_local(301) 
  reac_source_local(09,301) = - reac_rate_local(301) 
  reac_source_local(09,302) = + reac_rate_local(302) 
  reac_source_local(10,302) = - reac_rate_local(302) 
  reac_source_local(10,303) = + reac_rate_local(303) 
  reac_source_local(11,303) = - reac_rate_local(303) 
  reac_source_local(05,304) = + reac_rate_local(304) 
  reac_source_local(09,304) = - reac_rate_local(304) 
  reac_source_local(09,305) = + reac_rate_local(305) 
  reac_source_local(10,305) = - reac_rate_local(305) 
  reac_source_local(10,306) = + reac_rate_local(306) 
  reac_source_local(11,306) = - reac_rate_local(306) 
  reac_source_local(05,307) = + reac_rate_local(307) 
  reac_source_local(09,307) = - reac_rate_local(307) 
  reac_source_local(09,308) = + reac_rate_local(308) 
  reac_source_local(10,308) = - reac_rate_local(308) 
  reac_source_local(10,309) = + reac_rate_local(309) 
  reac_source_local(11,309) = - reac_rate_local(309) 
  reac_source_local(03,310) = + reac_rate_local(310) 
  reac_source_local(15,310) = - reac_rate_local(310) * 2.d0
  reac_source_local(16,310) = + reac_rate_local(310) 
  reac_source_local(03,311) = + reac_rate_local(311) 
  reac_source_local(15,311) = - reac_rate_local(311) 
  reac_source_local(16,311) = - reac_rate_local(311) 
  reac_source_local(17,311) = + reac_rate_local(311) 
  reac_source_local(03,312) = + reac_rate_local(312) 
  reac_source_local(15,312) = - reac_rate_local(312) 
  reac_source_local(17,312) = - reac_rate_local(312) 
  reac_source_local(18,312) = + reac_rate_local(312) 
  reac_source_local(03,313) = + reac_rate_local(313) 
  reac_source_local(15,313) = - reac_rate_local(313) 
  reac_source_local(18,313) = - reac_rate_local(313) 
  reac_source_local(19,313) = + reac_rate_local(313) 
  reac_source_local(03,314) = + reac_rate_local(314) 
  reac_source_local(15,314) = - reac_rate_local(314) 
  reac_source_local(19,314) = - reac_rate_local(314) 
  reac_source_local(20,314) = + reac_rate_local(314) 
  reac_source_local(03,315) = + reac_rate_local(315) 
  reac_source_local(15,315) = - reac_rate_local(315) 
  reac_source_local(20,315) = - reac_rate_local(315) 
  reac_source_local(21,315) = + reac_rate_local(315) 
  reac_source_local(03,316) = + reac_rate_local(316) 
  reac_source_local(15,316) = - reac_rate_local(316) 
  reac_source_local(21,316) = - reac_rate_local(316) 
  reac_source_local(22,316) = + reac_rate_local(316) 
  reac_source_local(03,317) = - reac_rate_local(317) 
  reac_source_local(15,317) = + reac_rate_local(317) * 2.d0
  reac_source_local(16,317) = - reac_rate_local(317) 
  reac_source_local(15,318) = + reac_rate_local(318) 
  reac_source_local(16,318) = - reac_rate_local(318) * 2.d0
  reac_source_local(17,318) = + reac_rate_local(318) 
  reac_source_local(15,319) = + reac_rate_local(319) 
  reac_source_local(16,319) = - reac_rate_local(319) 
  reac_source_local(17,319) = - reac_rate_local(319) 
  reac_source_local(18,319) = + reac_rate_local(319) 
  reac_source_local(15,320) = + reac_rate_local(320) 
  reac_source_local(16,320) = - reac_rate_local(320) 
  reac_source_local(18,320) = - reac_rate_local(320) 
  reac_source_local(19,320) = + reac_rate_local(320) 
  reac_source_local(15,321) = + reac_rate_local(321) 
  reac_source_local(16,321) = - reac_rate_local(321) 
  reac_source_local(19,321) = - reac_rate_local(321) 
  reac_source_local(20,321) = + reac_rate_local(321) 
  reac_source_local(15,322) = + reac_rate_local(322) 
  reac_source_local(16,322) = - reac_rate_local(322) 
  reac_source_local(20,322) = - reac_rate_local(322) 
  reac_source_local(21,322) = + reac_rate_local(322) 
  reac_source_local(15,323) = + reac_rate_local(323) 
  reac_source_local(16,323) = - reac_rate_local(323) 
  reac_source_local(21,323) = - reac_rate_local(323) 
  reac_source_local(22,323) = + reac_rate_local(323) 
  reac_source_local(03,324) = - reac_rate_local(324) 
  reac_source_local(15,324) = + reac_rate_local(324) 
  reac_source_local(16,324) = + reac_rate_local(324) 
  reac_source_local(17,324) = - reac_rate_local(324) 
  reac_source_local(15,325) = - reac_rate_local(325) 
  reac_source_local(16,325) = + reac_rate_local(325) * 2.d0
  reac_source_local(17,325) = - reac_rate_local(325) 
  reac_source_local(16,326) = + reac_rate_local(326) 
  reac_source_local(17,326) = - reac_rate_local(326) * 2.d0
  reac_source_local(18,326) = + reac_rate_local(326) 
  reac_source_local(16,327) = + reac_rate_local(327) 
  reac_source_local(17,327) = - reac_rate_local(327) 
  reac_source_local(18,327) = - reac_rate_local(327) 
  reac_source_local(19,327) = + reac_rate_local(327) 
  reac_source_local(16,328) = + reac_rate_local(328) 
  reac_source_local(17,328) = - reac_rate_local(328) 
  reac_source_local(19,328) = - reac_rate_local(328) 
  reac_source_local(20,328) = + reac_rate_local(328) 
  reac_source_local(16,329) = + reac_rate_local(329) 
  reac_source_local(17,329) = - reac_rate_local(329) 
  reac_source_local(20,329) = - reac_rate_local(329) 
  reac_source_local(21,329) = + reac_rate_local(329) 
  reac_source_local(16,330) = + reac_rate_local(330) 
  reac_source_local(17,330) = - reac_rate_local(330) 
  reac_source_local(21,330) = - reac_rate_local(330) 
  reac_source_local(22,330) = + reac_rate_local(330) 
  reac_source_local(03,331) = - reac_rate_local(331) 
  reac_source_local(15,331) = + reac_rate_local(331) 
  reac_source_local(17,331) = + reac_rate_local(331) 
  reac_source_local(18,331) = - reac_rate_local(331) 
  reac_source_local(15,332) = - reac_rate_local(332) 
  reac_source_local(16,332) = + reac_rate_local(332) 
  reac_source_local(17,332) = + reac_rate_local(332) 
  reac_source_local(18,332) = - reac_rate_local(332) 
  reac_source_local(16,333) = - reac_rate_local(333) 
  reac_source_local(17,333) = + reac_rate_local(333) * 2.d0
  reac_source_local(18,333) = - reac_rate_local(333) 
  reac_source_local(17,334) = + reac_rate_local(334) 
  reac_source_local(18,334) = - reac_rate_local(334) * 2.d0
  reac_source_local(19,334) = + reac_rate_local(334) 
  reac_source_local(17,335) = + reac_rate_local(335) 
  reac_source_local(18,335) = - reac_rate_local(335) 
  reac_source_local(19,335) = - reac_rate_local(335) 
  reac_source_local(20,335) = + reac_rate_local(335) 
  reac_source_local(17,336) = + reac_rate_local(336) 
  reac_source_local(18,336) = - reac_rate_local(336) 
  reac_source_local(20,336) = - reac_rate_local(336) 
  reac_source_local(21,336) = + reac_rate_local(336) 
  reac_source_local(17,337) = + reac_rate_local(337) 
  reac_source_local(18,337) = - reac_rate_local(337) 
  reac_source_local(21,337) = - reac_rate_local(337) 
  reac_source_local(22,337) = + reac_rate_local(337) 
  reac_source_local(03,338) = - reac_rate_local(338) 
  reac_source_local(15,338) = + reac_rate_local(338) 
  reac_source_local(18,338) = + reac_rate_local(338) 
  reac_source_local(19,338) = - reac_rate_local(338) 
  reac_source_local(15,339) = - reac_rate_local(339) 
  reac_source_local(16,339) = + reac_rate_local(339) 
  reac_source_local(18,339) = + reac_rate_local(339) 
  reac_source_local(19,339) = - reac_rate_local(339) 
  reac_source_local(16,340) = - reac_rate_local(340) 
  reac_source_local(17,340) = + reac_rate_local(340) 
  reac_source_local(18,340) = + reac_rate_local(340) 
  reac_source_local(19,340) = - reac_rate_local(340) 
  reac_source_local(17,341) = - reac_rate_local(341) 
  reac_source_local(18,341) = + reac_rate_local(341) * 2.d0
  reac_source_local(19,341) = - reac_rate_local(341) 
  reac_source_local(18,342) = + reac_rate_local(342) 
  reac_source_local(19,342) = - reac_rate_local(342) * 2.d0
  reac_source_local(20,342) = + reac_rate_local(342) 
  reac_source_local(18,343) = + reac_rate_local(343) 
  reac_source_local(19,343) = - reac_rate_local(343) 
  reac_source_local(20,343) = - reac_rate_local(343) 
  reac_source_local(21,343) = + reac_rate_local(343) 
  reac_source_local(18,344) = + reac_rate_local(344) 
  reac_source_local(19,344) = - reac_rate_local(344) 
  reac_source_local(21,344) = - reac_rate_local(344) 
  reac_source_local(22,344) = + reac_rate_local(344) 
  reac_source_local(03,345) = - reac_rate_local(345) 
  reac_source_local(15,345) = + reac_rate_local(345) 
  reac_source_local(19,345) = + reac_rate_local(345) 
  reac_source_local(20,345) = - reac_rate_local(345) 
  reac_source_local(15,346) = - reac_rate_local(346) 
  reac_source_local(16,346) = + reac_rate_local(346) 
  reac_source_local(19,346) = + reac_rate_local(346) 
  reac_source_local(20,346) = - reac_rate_local(346) 
  reac_source_local(16,347) = - reac_rate_local(347) 
  reac_source_local(17,347) = + reac_rate_local(347) 
  reac_source_local(19,347) = + reac_rate_local(347) 
  reac_source_local(20,347) = - reac_rate_local(347) 
  reac_source_local(17,348) = - reac_rate_local(348) 
  reac_source_local(18,348) = + reac_rate_local(348) 
  reac_source_local(19,348) = + reac_rate_local(348) 
  reac_source_local(20,348) = - reac_rate_local(348) 
  reac_source_local(18,349) = - reac_rate_local(349) 
  reac_source_local(19,349) = + reac_rate_local(349) * 2.d0
  reac_source_local(20,349) = - reac_rate_local(349) 
  reac_source_local(19,350) = + reac_rate_local(350) 
  reac_source_local(20,350) = - reac_rate_local(350) * 2.d0
  reac_source_local(21,350) = + reac_rate_local(350) 
  reac_source_local(19,351) = + reac_rate_local(351) 
  reac_source_local(20,351) = - reac_rate_local(351) 
  reac_source_local(21,351) = - reac_rate_local(351) 
  reac_source_local(22,351) = + reac_rate_local(351) 
  reac_source_local(03,352) = - reac_rate_local(352) 
  reac_source_local(15,352) = + reac_rate_local(352) 
  reac_source_local(20,352) = + reac_rate_local(352) 
  reac_source_local(21,352) = - reac_rate_local(352) 
  reac_source_local(15,353) = - reac_rate_local(353) 
  reac_source_local(16,353) = + reac_rate_local(353) 
  reac_source_local(20,353) = + reac_rate_local(353) 
  reac_source_local(21,353) = - reac_rate_local(353) 
  reac_source_local(16,354) = - reac_rate_local(354) 
  reac_source_local(17,354) = + reac_rate_local(354) 
  reac_source_local(20,354) = + reac_rate_local(354) 
  reac_source_local(21,354) = - reac_rate_local(354) 
  reac_source_local(17,355) = - reac_rate_local(355) 
  reac_source_local(18,355) = + reac_rate_local(355) 
  reac_source_local(20,355) = + reac_rate_local(355) 
  reac_source_local(21,355) = - reac_rate_local(355) 
  reac_source_local(18,356) = - reac_rate_local(356) 
  reac_source_local(19,356) = + reac_rate_local(356) 
  reac_source_local(20,356) = + reac_rate_local(356) 
  reac_source_local(21,356) = - reac_rate_local(356) 
  reac_source_local(19,357) = - reac_rate_local(357) 
  reac_source_local(20,357) = + reac_rate_local(357) * 2.d0
  reac_source_local(21,357) = - reac_rate_local(357) 
  reac_source_local(20,358) = + reac_rate_local(358) 
  reac_source_local(21,358) = - reac_rate_local(358) * 2.d0
  reac_source_local(22,358) = + reac_rate_local(358) 
  reac_source_local(03,359) = - reac_rate_local(359) 
  reac_source_local(15,359) = + reac_rate_local(359) 
  reac_source_local(21,359) = + reac_rate_local(359) 
  reac_source_local(22,359) = - reac_rate_local(359) 
  reac_source_local(15,360) = - reac_rate_local(360) 
  reac_source_local(16,360) = + reac_rate_local(360) 
  reac_source_local(21,360) = + reac_rate_local(360) 
  reac_source_local(22,360) = - reac_rate_local(360) 
  reac_source_local(16,361) = - reac_rate_local(361) 
  reac_source_local(17,361) = + reac_rate_local(361) 
  reac_source_local(21,361) = + reac_rate_local(361) 
  reac_source_local(22,361) = - reac_rate_local(361) 
  reac_source_local(17,362) = - reac_rate_local(362) 
  reac_source_local(18,362) = + reac_rate_local(362) 
  reac_source_local(21,362) = + reac_rate_local(362) 
  reac_source_local(22,362) = - reac_rate_local(362) 
  reac_source_local(18,363) = - reac_rate_local(363) 
  reac_source_local(19,363) = + reac_rate_local(363) 
  reac_source_local(21,363) = + reac_rate_local(363) 
  reac_source_local(22,363) = - reac_rate_local(363) 
  reac_source_local(19,364) = - reac_rate_local(364) 
  reac_source_local(20,364) = + reac_rate_local(364) 
  reac_source_local(21,364) = + reac_rate_local(364) 
  reac_source_local(22,364) = - reac_rate_local(364) 
  reac_source_local(20,365) = - reac_rate_local(365) 
  reac_source_local(21,365) = + reac_rate_local(365) * 2.d0
  reac_source_local(22,365) = - reac_rate_local(365) 
  reac_source_local(05,366) = + reac_rate_local(366) 
  reac_source_local(09,366) = - reac_rate_local(366) * 2.d0
  reac_source_local(10,366) = + reac_rate_local(366) 
  reac_source_local(05,367) = + reac_rate_local(367) 
  reac_source_local(09,367) = - reac_rate_local(367) 
  reac_source_local(10,367) = - reac_rate_local(367) 
  reac_source_local(11,367) = + reac_rate_local(367) 
  reac_source_local(05,368) = - reac_rate_local(368) 
  reac_source_local(09,368) = + reac_rate_local(368) * 2.d0
  reac_source_local(10,368) = - reac_rate_local(368) 
  reac_source_local(09,369) = + reac_rate_local(369) 
  reac_source_local(10,369) = - reac_rate_local(369) * 2.d0
  reac_source_local(11,369) = + reac_rate_local(369) 
  reac_source_local(05,370) = - reac_rate_local(370) 
  reac_source_local(09,370) = + reac_rate_local(370) 
  reac_source_local(10,370) = + reac_rate_local(370) 
  reac_source_local(11,370) = - reac_rate_local(370) 
  reac_source_local(09,371) = - reac_rate_local(371) 
  reac_source_local(10,371) = + reac_rate_local(371) * 2.d0
  reac_source_local(11,371) = - reac_rate_local(371) 
  reac_source_local(03,372) = - reac_rate_local(372) 
  reac_source_local(05,372) = + reac_rate_local(372) 
  reac_source_local(09,372) = - reac_rate_local(372) 
  reac_source_local(15,372) = + reac_rate_local(372) 
  reac_source_local(05,373) = + reac_rate_local(373) 
  reac_source_local(09,373) = - reac_rate_local(373) 
  reac_source_local(15,373) = - reac_rate_local(373) 
  reac_source_local(16,373) = + reac_rate_local(373) 
  reac_source_local(05,374) = + reac_rate_local(374) 
  reac_source_local(09,374) = - reac_rate_local(374) 
  reac_source_local(16,374) = - reac_rate_local(374) 
  reac_source_local(17,374) = + reac_rate_local(374) 
  reac_source_local(05,375) = + reac_rate_local(375) 
  reac_source_local(09,375) = - reac_rate_local(375) 
  reac_source_local(17,375) = - reac_rate_local(375) 
  reac_source_local(18,375) = + reac_rate_local(375) 
  reac_source_local(05,376) = + reac_rate_local(376) 
  reac_source_local(09,376) = - reac_rate_local(376) 
  reac_source_local(18,376) = - reac_rate_local(376) 
  reac_source_local(19,376) = + reac_rate_local(376) 
  reac_source_local(05,377) = + reac_rate_local(377) 
  reac_source_local(09,377) = - reac_rate_local(377) 
  reac_source_local(19,377) = - reac_rate_local(377) 
  reac_source_local(20,377) = + reac_rate_local(377) 
  reac_source_local(05,378) = + reac_rate_local(378) 
  reac_source_local(09,378) = - reac_rate_local(378) 
  reac_source_local(20,378) = - reac_rate_local(378) 
  reac_source_local(21,378) = + reac_rate_local(378) 
  reac_source_local(05,379) = + reac_rate_local(379) 
  reac_source_local(09,379) = - reac_rate_local(379) 
  reac_source_local(21,379) = - reac_rate_local(379) 
  reac_source_local(22,379) = + reac_rate_local(379) 
  reac_source_local(03,380) = - reac_rate_local(380) 
  reac_source_local(09,380) = + reac_rate_local(380) 
  reac_source_local(10,380) = - reac_rate_local(380) 
  reac_source_local(15,380) = + reac_rate_local(380) 
  reac_source_local(09,381) = + reac_rate_local(381) 
  reac_source_local(10,381) = - reac_rate_local(381) 
  reac_source_local(15,381) = - reac_rate_local(381) 
  reac_source_local(16,381) = + reac_rate_local(381) 
  reac_source_local(09,382) = + reac_rate_local(382) 
  reac_source_local(10,382) = - reac_rate_local(382) 
  reac_source_local(16,382) = - reac_rate_local(382) 
  reac_source_local(17,382) = + reac_rate_local(382) 
  reac_source_local(09,383) = + reac_rate_local(383) 
  reac_source_local(10,383) = - reac_rate_local(383) 
  reac_source_local(17,383) = - reac_rate_local(383) 
  reac_source_local(18,383) = + reac_rate_local(383) 
  reac_source_local(09,384) = + reac_rate_local(384) 
  reac_source_local(10,384) = - reac_rate_local(384) 
  reac_source_local(18,384) = - reac_rate_local(384) 
  reac_source_local(19,384) = + reac_rate_local(384) 
  reac_source_local(09,385) = + reac_rate_local(385) 
  reac_source_local(10,385) = - reac_rate_local(385) 
  reac_source_local(19,385) = - reac_rate_local(385) 
  reac_source_local(20,385) = + reac_rate_local(385) 
  reac_source_local(09,386) = + reac_rate_local(386) 
  reac_source_local(10,386) = - reac_rate_local(386) 
  reac_source_local(20,386) = - reac_rate_local(386) 
  reac_source_local(21,386) = + reac_rate_local(386) 
  reac_source_local(09,387) = + reac_rate_local(387) 
  reac_source_local(10,387) = - reac_rate_local(387) 
  reac_source_local(21,387) = - reac_rate_local(387) 
  reac_source_local(22,387) = + reac_rate_local(387) 
  reac_source_local(03,388) = - reac_rate_local(388) 
  reac_source_local(10,388) = + reac_rate_local(388) 
  reac_source_local(11,388) = - reac_rate_local(388) 
  reac_source_local(15,388) = + reac_rate_local(388) 
  reac_source_local(10,389) = + reac_rate_local(389) 
  reac_source_local(11,389) = - reac_rate_local(389) 
  reac_source_local(15,389) = - reac_rate_local(389) 
  reac_source_local(16,389) = + reac_rate_local(389) 
  reac_source_local(10,390) = + reac_rate_local(390) 
  reac_source_local(11,390) = - reac_rate_local(390) 
  reac_source_local(16,390) = - reac_rate_local(390) 
  reac_source_local(17,390) = + reac_rate_local(390) 
  reac_source_local(10,391) = + reac_rate_local(391) 
  reac_source_local(11,391) = - reac_rate_local(391) 
  reac_source_local(17,391) = - reac_rate_local(391) 
  reac_source_local(18,391) = + reac_rate_local(391) 
  reac_source_local(10,392) = + reac_rate_local(392) 
  reac_source_local(11,392) = - reac_rate_local(392) 
  reac_source_local(18,392) = - reac_rate_local(392) 
  reac_source_local(19,392) = + reac_rate_local(392) 
  reac_source_local(10,393) = + reac_rate_local(393) 
  reac_source_local(11,393) = - reac_rate_local(393) 
  reac_source_local(19,393) = - reac_rate_local(393) 
  reac_source_local(20,393) = + reac_rate_local(393) 
  reac_source_local(10,394) = + reac_rate_local(394) 
  reac_source_local(11,394) = - reac_rate_local(394) 
  reac_source_local(20,394) = - reac_rate_local(394) 
  reac_source_local(21,394) = + reac_rate_local(394) 
  reac_source_local(10,395) = + reac_rate_local(395) 
  reac_source_local(11,395) = - reac_rate_local(395) 
  reac_source_local(21,395) = - reac_rate_local(395) 
  reac_source_local(22,395) = + reac_rate_local(395) 
  reac_source_local(03,396) = + reac_rate_local(396) 
  reac_source_local(05,396) = - reac_rate_local(396) 
  reac_source_local(09,396) = + reac_rate_local(396) 
  reac_source_local(15,396) = - reac_rate_local(396) 
  reac_source_local(05,397) = - reac_rate_local(397) 
  reac_source_local(09,397) = + reac_rate_local(397) 
  reac_source_local(15,397) = + reac_rate_local(397) 
  reac_source_local(16,397) = - reac_rate_local(397) 
  reac_source_local(05,398) = - reac_rate_local(398) 
  reac_source_local(09,398) = + reac_rate_local(398) 
  reac_source_local(16,398) = + reac_rate_local(398) 
  reac_source_local(17,398) = - reac_rate_local(398) 
  reac_source_local(05,399) = - reac_rate_local(399) 
  reac_source_local(09,399) = + reac_rate_local(399) 
  reac_source_local(17,399) = + reac_rate_local(399) 
  reac_source_local(18,399) = - reac_rate_local(399) 
  reac_source_local(05,400) = - reac_rate_local(400) 
  reac_source_local(09,400) = + reac_rate_local(400) 
  reac_source_local(18,400) = + reac_rate_local(400) 
  reac_source_local(19,400) = - reac_rate_local(400) 
  reac_source_local(05,401) = - reac_rate_local(401) 
  reac_source_local(09,401) = + reac_rate_local(401) 
  reac_source_local(19,401) = + reac_rate_local(401) 
  reac_source_local(20,401) = - reac_rate_local(401) 
  reac_source_local(05,402) = - reac_rate_local(402) 
  reac_source_local(09,402) = + reac_rate_local(402) 
  reac_source_local(20,402) = + reac_rate_local(402) 
  reac_source_local(21,402) = - reac_rate_local(402) 
  reac_source_local(05,403) = - reac_rate_local(403) 
  reac_source_local(09,403) = + reac_rate_local(403) 
  reac_source_local(21,403) = + reac_rate_local(403) 
  reac_source_local(22,403) = - reac_rate_local(403) 
  reac_source_local(03,404) = + reac_rate_local(404) 
  reac_source_local(09,404) = - reac_rate_local(404) 
  reac_source_local(10,404) = + reac_rate_local(404) 
  reac_source_local(15,404) = - reac_rate_local(404) 
  reac_source_local(09,405) = - reac_rate_local(405) 
  reac_source_local(10,405) = + reac_rate_local(405) 
  reac_source_local(15,405) = + reac_rate_local(405) 
  reac_source_local(16,405) = - reac_rate_local(405) 
  reac_source_local(09,406) = - reac_rate_local(406) 
  reac_source_local(10,406) = + reac_rate_local(406) 
  reac_source_local(16,406) = + reac_rate_local(406) 
  reac_source_local(17,406) = - reac_rate_local(406) 
  reac_source_local(09,407) = - reac_rate_local(407) 
  reac_source_local(10,407) = + reac_rate_local(407) 
  reac_source_local(17,407) = + reac_rate_local(407) 
  reac_source_local(18,407) = - reac_rate_local(407) 
  reac_source_local(09,408) = - reac_rate_local(408) 
  reac_source_local(10,408) = + reac_rate_local(408) 
  reac_source_local(18,408) = + reac_rate_local(408) 
  reac_source_local(19,408) = - reac_rate_local(408) 
  reac_source_local(09,409) = - reac_rate_local(409) 
  reac_source_local(10,409) = + reac_rate_local(409) 
  reac_source_local(19,409) = + reac_rate_local(409) 
  reac_source_local(20,409) = - reac_rate_local(409) 
  reac_source_local(09,410) = - reac_rate_local(410) 
  reac_source_local(10,410) = + reac_rate_local(410) 
  reac_source_local(20,410) = + reac_rate_local(410) 
  reac_source_local(21,410) = - reac_rate_local(410) 
  reac_source_local(09,411) = - reac_rate_local(411) 
  reac_source_local(10,411) = + reac_rate_local(411) 
  reac_source_local(21,411) = + reac_rate_local(411) 
  reac_source_local(22,411) = - reac_rate_local(411) 
  reac_source_local(03,412) = + reac_rate_local(412) 
  reac_source_local(10,412) = - reac_rate_local(412) 
  reac_source_local(11,412) = + reac_rate_local(412) 
  reac_source_local(15,412) = - reac_rate_local(412) 
  reac_source_local(10,413) = - reac_rate_local(413) 
  reac_source_local(11,413) = + reac_rate_local(413) 
  reac_source_local(15,413) = + reac_rate_local(413) 
  reac_source_local(16,413) = - reac_rate_local(413) 
  reac_source_local(10,414) = - reac_rate_local(414) 
  reac_source_local(11,414) = + reac_rate_local(414) 
  reac_source_local(16,414) = + reac_rate_local(414) 
  reac_source_local(17,414) = - reac_rate_local(414) 
  reac_source_local(10,415) = - reac_rate_local(415) 
  reac_source_local(11,415) = + reac_rate_local(415) 
  reac_source_local(17,415) = + reac_rate_local(415) 
  reac_source_local(18,415) = - reac_rate_local(415) 
  reac_source_local(10,416) = - reac_rate_local(416) 
  reac_source_local(11,416) = + reac_rate_local(416) 
  reac_source_local(18,416) = + reac_rate_local(416) 
  reac_source_local(19,416) = - reac_rate_local(416) 
  reac_source_local(10,417) = - reac_rate_local(417) 
  reac_source_local(11,417) = + reac_rate_local(417) 
  reac_source_local(19,417) = + reac_rate_local(417) 
  reac_source_local(20,417) = - reac_rate_local(417) 
  reac_source_local(10,418) = - reac_rate_local(418) 
  reac_source_local(11,418) = + reac_rate_local(418) 
  reac_source_local(20,418) = + reac_rate_local(418) 
  reac_source_local(21,418) = - reac_rate_local(418) 
  reac_source_local(10,419) = - reac_rate_local(419) 
  reac_source_local(11,419) = + reac_rate_local(419) 
  reac_source_local(21,419) = + reac_rate_local(419) 
  reac_source_local(22,419) = - reac_rate_local(419) 
  reac_source_local(03,420) = - reac_rate_local(420) 
  reac_source_local(05,420) = + reac_rate_local(420) 
  reac_source_local(09,420) = - reac_rate_local(420) 
  reac_source_local(16,420) = + reac_rate_local(420) 
  reac_source_local(05,421) = + reac_rate_local(421) 
  reac_source_local(09,421) = - reac_rate_local(421) 
  reac_source_local(15,421) = - reac_rate_local(421) 
  reac_source_local(17,421) = + reac_rate_local(421) 
  reac_source_local(05,422) = + reac_rate_local(422) 
  reac_source_local(09,422) = - reac_rate_local(422) 
  reac_source_local(16,422) = - reac_rate_local(422) 
  reac_source_local(18,422) = + reac_rate_local(422) 
  reac_source_local(05,423) = + reac_rate_local(423) 
  reac_source_local(09,423) = - reac_rate_local(423) 
  reac_source_local(17,423) = - reac_rate_local(423) 
  reac_source_local(19,423) = + reac_rate_local(423) 
  reac_source_local(05,424) = + reac_rate_local(424) 
  reac_source_local(09,424) = - reac_rate_local(424) 
  reac_source_local(18,424) = - reac_rate_local(424) 
  reac_source_local(20,424) = + reac_rate_local(424) 
  reac_source_local(05,425) = + reac_rate_local(425) 
  reac_source_local(09,425) = - reac_rate_local(425) 
  reac_source_local(19,425) = - reac_rate_local(425) 
  reac_source_local(21,425) = + reac_rate_local(425) 
  reac_source_local(05,426) = + reac_rate_local(426) 
  reac_source_local(09,426) = - reac_rate_local(426) 
  reac_source_local(20,426) = - reac_rate_local(426) 
  reac_source_local(22,426) = + reac_rate_local(426) 
  reac_source_local(03,427) = - reac_rate_local(427) 
  reac_source_local(09,427) = + reac_rate_local(427) 
  reac_source_local(10,427) = - reac_rate_local(427) 
  reac_source_local(16,427) = + reac_rate_local(427) 
  reac_source_local(09,428) = + reac_rate_local(428) 
  reac_source_local(10,428) = - reac_rate_local(428) 
  reac_source_local(15,428) = - reac_rate_local(428) 
  reac_source_local(17,428) = + reac_rate_local(428) 
  reac_source_local(09,429) = + reac_rate_local(429) 
  reac_source_local(10,429) = - reac_rate_local(429) 
  reac_source_local(16,429) = - reac_rate_local(429) 
  reac_source_local(18,429) = + reac_rate_local(429) 
  reac_source_local(09,430) = + reac_rate_local(430) 
  reac_source_local(10,430) = - reac_rate_local(430) 
  reac_source_local(17,430) = - reac_rate_local(430) 
  reac_source_local(19,430) = + reac_rate_local(430) 
  reac_source_local(09,431) = + reac_rate_local(431) 
  reac_source_local(10,431) = - reac_rate_local(431) 
  reac_source_local(18,431) = - reac_rate_local(431) 
  reac_source_local(20,431) = + reac_rate_local(431) 
  reac_source_local(09,432) = + reac_rate_local(432) 
  reac_source_local(10,432) = - reac_rate_local(432) 
  reac_source_local(19,432) = - reac_rate_local(432) 
  reac_source_local(21,432) = + reac_rate_local(432) 
  reac_source_local(09,433) = + reac_rate_local(433) 
  reac_source_local(10,433) = - reac_rate_local(433) 
  reac_source_local(20,433) = - reac_rate_local(433) 
  reac_source_local(22,433) = + reac_rate_local(433) 
  reac_source_local(03,434) = - reac_rate_local(434) 
  reac_source_local(10,434) = + reac_rate_local(434) 
  reac_source_local(11,434) = - reac_rate_local(434) 
  reac_source_local(16,434) = + reac_rate_local(434) 
  reac_source_local(10,435) = + reac_rate_local(435) 
  reac_source_local(11,435) = - reac_rate_local(435) 
  reac_source_local(15,435) = - reac_rate_local(435) 
  reac_source_local(17,435) = + reac_rate_local(435) 
  reac_source_local(10,436) = + reac_rate_local(436) 
  reac_source_local(11,436) = - reac_rate_local(436) 
  reac_source_local(16,436) = - reac_rate_local(436) 
  reac_source_local(18,436) = + reac_rate_local(436) 
  reac_source_local(10,437) = + reac_rate_local(437) 
  reac_source_local(11,437) = - reac_rate_local(437) 
  reac_source_local(17,437) = - reac_rate_local(437) 
  reac_source_local(19,437) = + reac_rate_local(437) 
  reac_source_local(10,438) = + reac_rate_local(438) 
  reac_source_local(11,438) = - reac_rate_local(438) 
  reac_source_local(18,438) = - reac_rate_local(438) 
  reac_source_local(20,438) = + reac_rate_local(438) 
  reac_source_local(10,439) = + reac_rate_local(439) 
  reac_source_local(11,439) = - reac_rate_local(439) 
  reac_source_local(19,439) = - reac_rate_local(439) 
  reac_source_local(21,439) = + reac_rate_local(439) 
  reac_source_local(10,440) = + reac_rate_local(440) 
  reac_source_local(11,440) = - reac_rate_local(440) 
  reac_source_local(20,440) = - reac_rate_local(440) 
  reac_source_local(22,440) = + reac_rate_local(440) 
  reac_source_local(03,441) = + reac_rate_local(441) 
  reac_source_local(05,441) = - reac_rate_local(441) 
  reac_source_local(09,441) = + reac_rate_local(441) 
  reac_source_local(16,441) = - reac_rate_local(441) 
  reac_source_local(05,442) = - reac_rate_local(442) 
  reac_source_local(09,442) = + reac_rate_local(442) 
  reac_source_local(15,442) = + reac_rate_local(442) 
  reac_source_local(17,442) = - reac_rate_local(442) 
  reac_source_local(05,443) = - reac_rate_local(443) 
  reac_source_local(09,443) = + reac_rate_local(443) 
  reac_source_local(16,443) = + reac_rate_local(443) 
  reac_source_local(18,443) = - reac_rate_local(443) 
  reac_source_local(05,444) = - reac_rate_local(444) 
  reac_source_local(09,444) = + reac_rate_local(444) 
  reac_source_local(17,444) = + reac_rate_local(444) 
  reac_source_local(19,444) = - reac_rate_local(444) 
  reac_source_local(05,445) = - reac_rate_local(445) 
  reac_source_local(09,445) = + reac_rate_local(445) 
  reac_source_local(18,445) = + reac_rate_local(445) 
  reac_source_local(20,445) = - reac_rate_local(445) 
  reac_source_local(05,446) = - reac_rate_local(446) 
  reac_source_local(09,446) = + reac_rate_local(446) 
  reac_source_local(19,446) = + reac_rate_local(446) 
  reac_source_local(21,446) = - reac_rate_local(446) 
  reac_source_local(05,447) = - reac_rate_local(447) 
  reac_source_local(09,447) = + reac_rate_local(447) 
  reac_source_local(20,447) = + reac_rate_local(447) 
  reac_source_local(22,447) = - reac_rate_local(447) 
  reac_source_local(03,448) = + reac_rate_local(448) 
  reac_source_local(09,448) = - reac_rate_local(448) 
  reac_source_local(10,448) = + reac_rate_local(448) 
  reac_source_local(16,448) = - reac_rate_local(448) 
  reac_source_local(09,449) = - reac_rate_local(449) 
  reac_source_local(10,449) = + reac_rate_local(449) 
  reac_source_local(15,449) = + reac_rate_local(449) 
  reac_source_local(17,449) = - reac_rate_local(449) 
  reac_source_local(09,450) = - reac_rate_local(450) 
  reac_source_local(10,450) = + reac_rate_local(450) 
  reac_source_local(16,450) = + reac_rate_local(450) 
  reac_source_local(18,450) = - reac_rate_local(450) 
  reac_source_local(09,451) = - reac_rate_local(451) 
  reac_source_local(10,451) = + reac_rate_local(451) 
  reac_source_local(17,451) = + reac_rate_local(451) 
  reac_source_local(19,451) = - reac_rate_local(451) 
  reac_source_local(09,452) = - reac_rate_local(452) 
  reac_source_local(10,452) = + reac_rate_local(452) 
  reac_source_local(18,452) = + reac_rate_local(452) 
  reac_source_local(20,452) = - reac_rate_local(452) 
  reac_source_local(09,453) = - reac_rate_local(453) 
  reac_source_local(10,453) = + reac_rate_local(453) 
  reac_source_local(19,453) = + reac_rate_local(453) 
  reac_source_local(21,453) = - reac_rate_local(453) 
  reac_source_local(09,454) = - reac_rate_local(454) 
  reac_source_local(10,454) = + reac_rate_local(454) 
  reac_source_local(20,454) = + reac_rate_local(454) 
  reac_source_local(22,454) = - reac_rate_local(454) 
  reac_source_local(03,455) = + reac_rate_local(455) 
  reac_source_local(10,455) = - reac_rate_local(455) 
  reac_source_local(11,455) = + reac_rate_local(455) 
  reac_source_local(16,455) = - reac_rate_local(455) 
  reac_source_local(10,456) = - reac_rate_local(456) 
  reac_source_local(11,456) = + reac_rate_local(456) 
  reac_source_local(15,456) = + reac_rate_local(456) 
  reac_source_local(17,456) = - reac_rate_local(456) 
  reac_source_local(10,457) = - reac_rate_local(457) 
  reac_source_local(11,457) = + reac_rate_local(457) 
  reac_source_local(16,457) = + reac_rate_local(457) 
  reac_source_local(18,457) = - reac_rate_local(457) 
  reac_source_local(10,458) = - reac_rate_local(458) 
  reac_source_local(11,458) = + reac_rate_local(458) 
  reac_source_local(17,458) = + reac_rate_local(458) 
  reac_source_local(19,458) = - reac_rate_local(458) 
  reac_source_local(10,459) = - reac_rate_local(459) 
  reac_source_local(11,459) = + reac_rate_local(459) 
  reac_source_local(18,459) = + reac_rate_local(459) 
  reac_source_local(20,459) = - reac_rate_local(459) 
  reac_source_local(10,460) = - reac_rate_local(460) 
  reac_source_local(11,460) = + reac_rate_local(460) 
  reac_source_local(19,460) = + reac_rate_local(460) 
  reac_source_local(21,460) = - reac_rate_local(460) 
  reac_source_local(10,461) = - reac_rate_local(461) 
  reac_source_local(11,461) = + reac_rate_local(461) 
  reac_source_local(20,461) = + reac_rate_local(461) 
  reac_source_local(22,461) = - reac_rate_local(461) 
  reac_source_local(03,462) = + reac_rate_local(462) 
  reac_source_local(25,462) = - reac_rate_local(462) 
  reac_source_local(03,463) = + reac_rate_local(463) 
  reac_source_local(23,463) = - reac_rate_local(463) 
  reac_source_local(03,464) = + reac_rate_local(464) 
  reac_source_local(24,464) = - reac_rate_local(464) 
  reac_source_local(03,465) = + reac_rate_local(465) 
  reac_source_local(26,465) = - reac_rate_local(465) 
  reac_source_local(24,466) = + reac_rate_local(466) 
  reac_source_local(25,466) = - reac_rate_local(466) 
  reac_source_local(23,467) = - reac_rate_local(467) 
  reac_source_local(24,467) = + reac_rate_local(467) 
  reac_source_local(24,469) = + reac_rate_local(469) 
  reac_source_local(26,469) = - reac_rate_local(469) 
  reac_source_local(21,470) = + reac_rate_local(470) 
  reac_source_local(22,470) = - reac_rate_local(470) 
  reac_source_local(20,471) = + reac_rate_local(471) 
  reac_source_local(21,471) = - reac_rate_local(471) 
  reac_source_local(19,472) = + reac_rate_local(472) 
  reac_source_local(20,472) = - reac_rate_local(472) 
  reac_source_local(18,473) = + reac_rate_local(473) 
  reac_source_local(19,473) = - reac_rate_local(473) 
  reac_source_local(17,474) = + reac_rate_local(474) 
  reac_source_local(18,474) = - reac_rate_local(474) 
  reac_source_local(16,475) = + reac_rate_local(475) 
  reac_source_local(17,475) = - reac_rate_local(475) 
  reac_source_local(15,476) = + reac_rate_local(476) 
  reac_source_local(16,476) = - reac_rate_local(476) 
  reac_source_local(03,477) = + reac_rate_local(477) 
  reac_source_local(15,477) = - reac_rate_local(477) 
  reac_source_local(10,478) = + reac_rate_local(478) 
  reac_source_local(11,478) = - reac_rate_local(478) 
  reac_source_local(09,479) = + reac_rate_local(479) 
  reac_source_local(10,479) = - reac_rate_local(479) 
  reac_source_local(05,480) = + reac_rate_local(480) 
  reac_source_local(09,480) = - reac_rate_local(480) 
  reac_source_local(05,481) = + reac_rate_local(481) 
  reac_source_local(12,481) = - reac_rate_local(481) 
  reac_source_local(08,482) = - reac_rate_local(482) 
  reac_source_local(40,482) = + reac_rate_local(482) 
  reac_source_local(45,482) = - reac_rate_local(482) 
  reac_source_local(08,483) = + reac_rate_local(483) 
  reac_source_local(40,483) = - reac_rate_local(483) 
  reac_source_local(45,483) = + reac_rate_local(483) 
  reac_source_local(40,484) = - reac_rate_local(484) 
  reac_source_local(41,484) = + reac_rate_local(484) 
  reac_source_local(44,484) = + reac_rate_local(484) 
  reac_source_local(45,484) = - reac_rate_local(484) 
  reac_source_local(41,485) = - reac_rate_local(485) 
  reac_source_local(42,485) = + reac_rate_local(485) 
  reac_source_local(44,485) = + reac_rate_local(485) 
  reac_source_local(45,485) = - reac_rate_local(485) 
  reac_source_local(42,486) = - reac_rate_local(486) 
  reac_source_local(43,486) = + reac_rate_local(486) 
  reac_source_local(44,486) = + reac_rate_local(486) 
  reac_source_local(45,486) = - reac_rate_local(486) 
  reac_source_local(03,487) = + reac_rate_local(487) 
  reac_source_local(43,487) = - reac_rate_local(487) * 2.d0
  reac_source_local(45,487) = + reac_rate_local(487) * 2.d0
  reac_source_local(05,488) = + reac_rate_local(488) 
  reac_source_local(44,488) = - reac_rate_local(488) * 2.d0
  reac_source_local(45,488) = + reac_rate_local(488) * 2.d0
  reac_source_local(08,489) = - reac_rate_local(489) 
  reac_source_local(41,489) = + reac_rate_local(489) 
  reac_source_local(44,489) = + reac_rate_local(489) 
  reac_source_local(45,489) = - reac_rate_local(489) * 2.d0
  reac_source_local(07,490) = - reac_rate_local(490) 
  reac_source_local(41,490) = + reac_rate_local(490) 
  reac_source_local(45,490) = - reac_rate_local(490) 
  reac_source_local(06,491) = - reac_rate_local(491) 
  reac_source_local(42,491) = + reac_rate_local(491) 
  reac_source_local(45,491) = - reac_rate_local(491) 
  reac_source_local(02,492) = - reac_rate_local(492) 
  reac_source_local(43,492) = + reac_rate_local(492) 
  reac_source_local(45,492) = - reac_rate_local(492) 
  reac_source_local(04,493) = - reac_rate_local(493) 
  reac_source_local(44,493) = + reac_rate_local(493) 
  reac_source_local(45,493) = - reac_rate_local(493) 
  reac_source_local(02,494) = - reac_rate_local(494) 
  reac_source_local(03,494) = + reac_rate_local(494) 
  reac_source_local(43,494) = - reac_rate_local(494) 
  reac_source_local(45,494) = + reac_rate_local(494) 
  reac_source_local(04,495) = - reac_rate_local(495) 
  reac_source_local(05,495) = + reac_rate_local(495) 
  reac_source_local(44,495) = - reac_rate_local(495) 
  reac_source_local(45,495) = + reac_rate_local(495) 
  reac_source_local(14,496) = - reac_rate_local(496) 
  reac_source_local(43,496) = + reac_rate_local(496) 
  reac_source_local(45,496) = - reac_rate_local(496) 
  reac_source_local(13,497) = - reac_rate_local(497) 
  reac_source_local(43,497) = + reac_rate_local(497) 
  reac_source_local(45,497) = - reac_rate_local(497) 
  reac_source_local(03,498) = + reac_rate_local(498) 
  reac_source_local(14,498) = - reac_rate_local(498) 
  reac_source_local(43,498) = - reac_rate_local(498) 
  reac_source_local(45,498) = + reac_rate_local(498) 
  reac_source_local(03,499) = + reac_rate_local(499) 
  reac_source_local(13,499) = - reac_rate_local(499) 
  reac_source_local(43,499) = - reac_rate_local(499) 
  reac_source_local(45,499) = + reac_rate_local(499) 
  reac_source_local(08,500) = + reac_rate_local(500) 
  reac_source_local(12,500) = - reac_rate_local(500) 
  reac_source_local(42,500) = - reac_rate_local(500) 
  reac_source_local(45,500) = + reac_rate_local(500) 
  reac_source_local(15,501) = - reac_rate_local(501) 
  reac_source_local(43,501) = + reac_rate_local(501) * 2.d0
  reac_source_local(45,501) = - reac_rate_local(501) * 2.d0
  reac_source_local(16,502) = - reac_rate_local(502) 
  reac_source_local(43,502) = + reac_rate_local(502) * 2.d0
  reac_source_local(45,502) = - reac_rate_local(502) * 2.d0
  reac_source_local(17,503) = - reac_rate_local(503) 
  reac_source_local(43,503) = + reac_rate_local(503) * 2.d0
  reac_source_local(45,503) = - reac_rate_local(503) * 2.d0
  reac_source_local(18,504) = - reac_rate_local(504) 
  reac_source_local(43,504) = + reac_rate_local(504) * 2.d0
  reac_source_local(45,504) = - reac_rate_local(504) * 2.d0
  reac_source_local(19,505) = - reac_rate_local(505) 
  reac_source_local(43,505) = + reac_rate_local(505) * 2.d0
  reac_source_local(45,505) = - reac_rate_local(505) * 2.d0
  reac_source_local(20,506) = - reac_rate_local(506) 
  reac_source_local(43,506) = + reac_rate_local(506) * 2.d0
  reac_source_local(45,506) = - reac_rate_local(506) * 2.d0
  reac_source_local(21,507) = - reac_rate_local(507) 
  reac_source_local(43,507) = + reac_rate_local(507) * 2.d0
  reac_source_local(45,507) = - reac_rate_local(507) * 2.d0
  reac_source_local(22,508) = - reac_rate_local(508) 
  reac_source_local(43,508) = + reac_rate_local(508) * 2.d0
  reac_source_local(45,508) = - reac_rate_local(508) * 2.d0
  reac_source_local(25,509) = - reac_rate_local(509) 
  reac_source_local(43,509) = + reac_rate_local(509) * 2.d0
  reac_source_local(45,509) = - reac_rate_local(509) * 2.d0
  reac_source_local(23,510) = - reac_rate_local(510) 
  reac_source_local(43,510) = + reac_rate_local(510) * 2.d0
  reac_source_local(45,510) = - reac_rate_local(510) * 2.d0
  reac_source_local(24,511) = - reac_rate_local(511) 
  reac_source_local(43,511) = + reac_rate_local(511) * 2.d0
  reac_source_local(45,511) = - reac_rate_local(511) * 2.d0
  reac_source_local(26,512) = - reac_rate_local(512) 
  reac_source_local(43,512) = + reac_rate_local(512) * 2.d0
  reac_source_local(45,512) = - reac_rate_local(512) * 2.d0
  reac_source_local(03,513) = - reac_rate_local(513) 
  reac_source_local(43,513) = + reac_rate_local(513) * 2.d0
  reac_source_local(45,513) = - reac_rate_local(513) * 2.d0
  reac_source_local(09,514) = - reac_rate_local(514) 
  reac_source_local(44,514) = + reac_rate_local(514) * 2.d0
  reac_source_local(45,514) = - reac_rate_local(514) * 2.d0
  reac_source_local(10,515) = - reac_rate_local(515) 
  reac_source_local(44,515) = + reac_rate_local(515) * 2.d0
  reac_source_local(45,515) = - reac_rate_local(515) * 2.d0
  reac_source_local(11,516) = - reac_rate_local(516) 
  reac_source_local(44,516) = + reac_rate_local(516) * 2.d0
  reac_source_local(45,516) = - reac_rate_local(516) * 2.d0
  reac_source_local(12,517) = - reac_rate_local(517) 
  reac_source_local(44,517) = + reac_rate_local(517) * 2.d0
  reac_source_local(45,517) = - reac_rate_local(517) * 2.d0
  reac_source_local(05,518) = - reac_rate_local(518) 
  reac_source_local(44,518) = + reac_rate_local(518) * 2.d0
  reac_source_local(45,518) = - reac_rate_local(518) * 2.d0
  return
end subroutine ZDPlasKin_reac_source_matrix
!-----------------------------------------------------------------------------------------------------------------------------------
!
! reaction source terms
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_fex(neq,t,y,ydot)
  implicit none
  integer,          intent(in)  :: neq
  double precision, intent(in)  :: t, y(neq)
  double precision, intent(out) :: ydot(neq)
  if( lgas_heating ) ZDPlasKin_cfg(1) = y(46)
  density(:) = y(1:species_max)
  call ZDPlasKin_reac_rates(t)
  rrt(001) = rrt(001) * density(01) * density(02) 
  rrt(002) = rrt(002) * density(01) * density(03) 
  rrt(003) = rrt(003) * density(01) * density(02) 
  rrt(004) = rrt(004) * density(01) * density(04) 
  rrt(005) = rrt(005) * density(01) * density(04) 
  rrt(006) = rrt(006) * density(01) * density(05) 
  rrt(007) = rrt(007) * density(01) * density(05) 
  rrt(008) = rrt(008) * density(01) * density(05) 
  rrt(009) = rrt(009) * density(01) * density(05) 
  rrt(010) = rrt(010) * density(01) * density(05) 
  rrt(011) = rrt(011) * density(01) * density(05) 
  rrt(012) = rrt(012) * density(01) * density(05) 
  rrt(013) = rrt(013) * density(01) * density(05) 
  rrt(014) = rrt(014) * density(01) * density(05) 
  rrt(015) = rrt(015) * density(01) * density(05) 
  rrt(016) = rrt(016) * density(01) * density(05) 
  rrt(017) = rrt(017) * density(01) * density(05) 
  rrt(018) = rrt(018) * density(01) * density(05) 
  rrt(019) = rrt(019) * density(01) * density(05) 
  rrt(020) = rrt(020) * density(01) * density(05) 
  rrt(021) = rrt(021) * density(01) * density(05) 
  rrt(022) = rrt(022) * density(01) * density(03) 
  rrt(023) = rrt(023) * density(01) * density(03) 
  rrt(024) = rrt(024) * density(01) * density(03) 
  rrt(025) = rrt(025) * density(01) * density(03) 
  rrt(026) = rrt(026) * density(01) * density(03) 
  rrt(027) = rrt(027) * density(01) * density(03) 
  rrt(028) = rrt(028) * density(01) * density(03) 
  rrt(029) = rrt(029) * density(01) * density(03) 
  rrt(030) = rrt(030) * density(01) * density(03) 
  rrt(031) = rrt(031) * density(01) * density(03) 
  rrt(032) = rrt(032) * density(01) * density(03) 
  rrt(033) = rrt(033) * density(01) * density(03) 
  rrt(034) = rrt(034) * density(01) * density(03) 
  rrt(035) = rrt(035) * density(01) * density(03) 
  rrt(036) = rrt(036) * density(01) * density(03) 
  rrt(037) = rrt(037) * density(01) * density(03) 
  rrt(038) = rrt(038) * density(01) * density(03) 
  rrt(039) = rrt(039) * density(01) * density(03) 
  rrt(040) = rrt(040) * density(01) * density(03) 
  rrt(041) = rrt(041) * density(01) * density(03) 
  rrt(042) = rrt(042) * density(01) * density(03) 
  rrt(043) = rrt(043) * density(01) * density(03) 
  rrt(044) = rrt(044) * density(01) * density(03) 
  rrt(045) = rrt(045) * density(01) * density(03) 
  rrt(046) = rrt(046) * density(01) * density(03) 
  rrt(047) = rrt(047) * density(01) * density(06) 
  rrt(048) = rrt(048) * density(01) * density(06) 
  rrt(049) = rrt(049) * density(01) * density(06) 
  rrt(050) = rrt(050) * density(01) * density(07) 
  rrt(051) = rrt(051) * density(01) * density(07) 
  rrt(052) = rrt(052) * density(01) * density(07) 
  rrt(053) = rrt(053) * density(01) * density(07) 
  rrt(054) = rrt(054) * density(01) * density(08) 
  rrt(055) = rrt(055) * density(01) * density(08) 
  rrt(056) = rrt(056) * density(01) * density(08) 
  rrt(057) = rrt(057) * density(01) * density(08) 
  rrt(058) = rrt(058) * density(01) * density(08) 
  rrt(059) = rrt(059) * density(01) * density(08) 
  rrt(060) = rrt(060) * density(01) * density(08) 
  rrt(061) = rrt(061) * density(01) * density(08) 
  rrt(062) = rrt(062) * density(01) * density(08) 
  rrt(063) = rrt(063) * density(01) * density(32) 
  rrt(064) = rrt(064) * density(01) * density(32) 
  rrt(065) = rrt(065) * density(01) * density(32) 
  rrt(066) = rrt(066) * density(01) * density(33) 
  rrt(067) = rrt(067) * density(01) * density(33) 
  rrt(068) = rrt(068) * density(01) * density(33) 
  rrt(069) = rrt(069) * density(01) * density(34) 
  rrt(070) = rrt(070) * density(01) * density(34) 
  rrt(071) = rrt(071) * density(01) * density(29) 
  rrt(072) = rrt(072) * density(01) * density(30) 
  rrt(073) = rrt(073) * density(01) * density(30) 
  rrt(074) = rrt(074) * density(01) * density(35) 
  rrt(075) = rrt(075) * density(01) * density(36) 
  rrt(076) = rrt(076) * density(01) * density(36) 
  rrt(077) = rrt(077) * density(01) * density(37) 
  rrt(078) = rrt(078) * density(01) * density(37) 
  rrt(079) = rrt(079) * density(01) * density(38) 
  rrt(080) = rrt(080) * density(01) * density(38) 
  rrt(081) = rrt(081) * density(01) * density(38) 
  rrt(082) = rrt(082) * density(01) * density(39) 
  rrt(083) = rrt(083) * density(01)**2 * density(31) 
  rrt(084) = rrt(084) * density(01) * density(31) 
  rrt(085) = rrt(085) * density(01)**2 * density(32) 
  rrt(086) = rrt(086) * density(01) * density(32) 
  rrt(087) = rrt(087) * density(08) * density(31) 
  rrt(088) = rrt(088) * density(08) * density(31) 
  rrt(089) = rrt(089) * density(08) * density(31) 
  rrt(090) = rrt(090) * density(05) * density(31) 
  rrt(091) = rrt(091) * density(02) * density(32) 
  rrt(092) = rrt(092) * density(25) * density(32) 
  rrt(093) = rrt(093) * density(05) * density(32) 
  rrt(094) = rrt(094) * density(08) * density(32) 
  rrt(095) = rrt(095) * density(02) * density(33) 
  rrt(096) = rrt(096) * density(02) * density(34) 
  rrt(097) = rrt(097) * density(03) * density(34) 
  rrt(098) = rrt(098) * density(08) * density(28) 
  rrt(099) = rrt(099) * density(06) * density(28) 
  rrt(100) = rrt(100) * density(07) * density(28) 
  rrt(101) = rrt(101) * density(04) * density(28) 
  rrt(102) = rrt(102) * density(05) * density(28) 
  rrt(103) = rrt(103) * density(04) * density(29) 
  rrt(104) = rrt(104) * density(05) * density(29) 
  rrt(105) = rrt(105) * density(08) * density(29) 
  rrt(106) = rrt(106) * density(03) * density(29) 
  rrt(107) = rrt(107) * density(05) * density(35) 
  rrt(108) = rrt(108) * density(05) * density(35) 
  rrt(109) = rrt(109) * density(08) * density(35) 
  rrt(110) = rrt(110) * density(08) * density(35) 
  rrt(111) = rrt(111) * density(03) * density(35) 
  rrt(112) = rrt(112) * density(08) * density(36) 
  rrt(113) = rrt(113) * density(08) * density(36) 
  rrt(114) = rrt(114) * density(05) * density(36) 
  rrt(115) = rrt(115) * density(08) * density(37) 
  rrt(116) = rrt(116) * density(08) * density(39) 
  rrt(117) = rrt(117) * density(03) 
  rrt(118) = rrt(118) * density(03) * density(04) 
  rrt(119) = rrt(119) * density(03) * density(05) 
  rrt(120) = rrt(120) * density(13) 
  rrt(121) = rrt(121) * density(03) * density(13) 
  rrt(122) = rrt(122) * density(05) * density(13) 
  rrt(123) = rrt(123) * density(08) * density(13) 
  rrt(124) = rrt(124) * density(03) * density(14) 
  rrt(125) = rrt(125) * density(02) * density(14) 
  rrt(126) = rrt(126) * density(05) * density(14) 
  rrt(127) = rrt(127) * density(05) * density(23) 
  rrt(128) = rrt(128) * density(03) * density(23) 
  rrt(129) = rrt(129) * density(04) * density(23) 
  rrt(130) = rrt(130) * density(02) * density(23) 
  rrt(131) = rrt(131) * density(03) * density(23) 
  rrt(132) = rrt(132) * density(23)**2 
  rrt(133) = rrt(133) * density(23)**2 
  rrt(134) = rrt(134) * density(04) * density(23) 
  rrt(135) = rrt(135) * density(03) * density(23) 
  rrt(136) = rrt(136) * density(23) * density(25) 
  rrt(137) = rrt(137) * density(02) * density(25) 
  rrt(138) = rrt(138) * density(02) * density(25) 
  rrt(139) = rrt(139) * density(03) * density(25) 
  rrt(140) = rrt(140) * density(25)**2 
  rrt(141) = rrt(141) * density(25)**2 
  rrt(142) = rrt(142) * density(25)**2 
  rrt(143) = rrt(143) * density(04) * density(25) 
  rrt(144) = rrt(144) * density(05) * density(25) 
  rrt(145) = rrt(145) * density(08) * density(25) 
  rrt(146) = rrt(146) * density(23) * density(25) 
  rrt(147) = rrt(147) * density(23) * density(25) 
  rrt(148) = rrt(148) * density(20) * density(25) 
  rrt(149) = rrt(149) * density(21) * density(25) 
  rrt(150) = rrt(150) * density(22) * density(25) 
  rrt(151) = rrt(151) * density(25)**2 
  rrt(152) = rrt(152) * density(08) * density(25) 
  rrt(153) = rrt(153) * density(04) * density(25) 
  rrt(154) = rrt(154) * density(05) * density(24) 
  rrt(155) = rrt(155) * density(03) * density(24) 
  rrt(156) = rrt(156) * density(03) * density(24) 
  rrt(157) = rrt(157) * density(03) * density(24) 
  rrt(158) = rrt(158) * density(15) * density(24) 
  rrt(159) = rrt(159) * density(16) * density(24) 
  rrt(160) = rrt(160) * density(04) * density(24) 
  rrt(161) = rrt(161) * density(02) * density(24) 
  rrt(162) = rrt(162) * density(02) * density(24) 
  rrt(163) = rrt(163) * density(03) * density(24) 
  rrt(164) = rrt(164) * density(24) * density(25) 
  rrt(165) = rrt(165) * density(03) * density(26) 
  rrt(166) = rrt(166) * density(02) * density(26) 
  rrt(167) = rrt(167) * density(03) * density(26) 
  rrt(168) = rrt(168) * density(03) * density(26) 
  rrt(169) = rrt(169) * density(03) * density(26) 
  rrt(170) = rrt(170) * density(04) * density(26) 
  rrt(171) = rrt(171) * density(02) * density(07) 
  rrt(172) = rrt(172) * density(02) * density(07) 
  rrt(173) = rrt(173) * density(02) * density(06) 
  rrt(174) = rrt(174) * density(02) * density(06) 
  rrt(175) = rrt(175) * density(02) * density(12) 
  rrt(176) = rrt(176) * density(02) * density(09) 
  rrt(177) = rrt(177) * density(02) * density(10) 
  rrt(178) = rrt(178) * density(02) * density(11) 
  rrt(179) = rrt(179) * density(02)**2 
  rrt(180) = rrt(180) * density(04) * density(06) 
  rrt(181) = rrt(181) * density(04) * density(07) 
  rrt(182) = rrt(182) * density(04) * density(08) 
  rrt(183) = rrt(183) * density(05) * density(07) 
  rrt(184) = rrt(184) * density(05) * density(06) 
  rrt(185) = rrt(185) * density(04) * density(05) 
  rrt(186) = rrt(186) * density(03) * density(05) 
  rrt(187) = rrt(187) * density(05)**2 
  rrt(188) = rrt(188) * density(06)**2 
  rrt(189) = rrt(189) * density(06) * density(07) 
  rrt(190) = rrt(190) * density(06)**2 
  rrt(191) = rrt(191) * density(06)**2 
  rrt(192) = rrt(192) * density(06) 
  rrt(193) = rrt(193) * density(02) * density(07) 
  rrt(194) = rrt(194) * density(07)**2 
  rrt(195) = rrt(195) * density(07) 
  rrt(196) = rrt(196) * density(07) * density(09) 
  rrt(197) = rrt(197) * density(07) * density(10) 
  rrt(198) = rrt(198) * density(07) * density(11) 
  rrt(199) = rrt(199) * density(06) * density(08) 
  rrt(200) = rrt(200) * density(08) 
  rrt(201) = rrt(201) * density(08) 
  rrt(202) = rrt(202) * density(02)**2 
  rrt(203) = rrt(203) * density(02)**3 
  rrt(204) = rrt(204) * density(02)**2 * density(04) 
  rrt(205) = rrt(205) * density(02)**2 * density(03) 
  rrt(206) = rrt(206) * density(02)**2 * density(05) 
  rrt(207) = rrt(207) * density(02)**3 
  rrt(208) = rrt(208) * density(02)**2 * density(04) 
  rrt(209) = rrt(209) * density(02)**2 * density(05) 
  rrt(210) = rrt(210) * density(02)**2 * density(03) 
  rrt(211) = rrt(211) * density(02)**2 * density(05) 
  rrt(212) = rrt(212) * density(02) * density(03) * density(05) 
  rrt(213) = rrt(213) * density(02) * density(05)**2 
  rrt(214) = rrt(214) * density(04)**2 * density(05) 
  rrt(215) = rrt(215) * density(03) * density(04)**2 
  rrt(216) = rrt(216) * density(02) * density(03) * density(04) 
  rrt(217) = rrt(217) * density(02) * density(04) * density(05) 
  rrt(218) = rrt(218) * density(03) * density(04) * density(06) 
  rrt(219) = rrt(219) * density(04) * density(05) * density(06) 
  rrt(220) = rrt(220) * density(03) * density(04) * density(07) 
  rrt(221) = rrt(221) * density(04) * density(05) * density(07) 
  rrt(222) = rrt(222) * density(03) * density(05) * density(06) 
  rrt(223) = rrt(223) * density(05)**2 * density(06) 
  rrt(224) = rrt(224) * density(25) 
  rrt(225) = rrt(225) * density(24) 
  rrt(226) = rrt(226) * density(23) 
  rrt(227) = rrt(227) * density(26) 
  rrt(228) = rrt(228) * density(14) 
  rrt(229) = rrt(229) * density(13) 
  rrt(230) = rrt(230) * density(14) 
  rrt(231) = rrt(231) * density(02) * density(03) * density(32) 
  rrt(232) = rrt(232) * density(03)**2 * density(32) 
  rrt(233) = rrt(233) * density(02) * density(03) * density(31) 
  rrt(234) = rrt(234) * density(03)**2 * density(31) 
  rrt(235) = rrt(235) * density(27) * density(29) 
  rrt(236) = rrt(236) * density(27) * density(30) 
  rrt(237) = rrt(237) * density(27) * density(32) 
  rrt(238) = rrt(238) * density(27) * density(34) 
  rrt(239) = rrt(239) * density(27) * density(39) 
  rrt(240) = rrt(240) * density(04) * density(27) 
  rrt(241) = rrt(241) * density(04) * density(27) 
  rrt(242) = rrt(242) * density(27) * density(37) 
  rrt(243) = rrt(243) * density(27) * density(38) 
  rrt(244) = rrt(244) * density(01) * density(04) 
  rrt(245) = rrt(245) * density(01) * density(29) 
  rrt(246) = rrt(246) * density(27) * density(28) 
  rrt(247) = rrt(247) * density(27) * density(29) 
  rrt(248) = rrt(248) * density(27) * density(30) 
  rrt(249) = rrt(249) * density(03) * density(27) * density(29) 
  rrt(250) = rrt(250) * density(05) * density(27) * density(29) 
  rrt(251) = rrt(251) * density(02) * density(27) * density(29) 
  rrt(252) = rrt(252) * density(04) * density(27) * density(29) 
  rrt(253) = rrt(253) * density(03) * density(27) * density(30) 
  rrt(254) = rrt(254) * density(05) * density(27) * density(30) 
  rrt(255) = rrt(255) * density(02) * density(27) * density(30) 
  rrt(256) = rrt(256) * density(04) * density(27) * density(30) 
  rrt(257) = rrt(257) * density(03) * density(27) * density(32) 
  rrt(258) = rrt(258) * density(05) * density(27) * density(32) 
  rrt(259) = rrt(259) * density(02) * density(27) * density(32) 
  rrt(260) = rrt(260) * density(04) * density(27) * density(32) 
  rrt(261) = rrt(261) * density(03) * density(27) * density(34) 
  rrt(262) = rrt(262) * density(05) * density(27) * density(34) 
  rrt(263) = rrt(263) * density(02) * density(27) * density(34) 
  rrt(264) = rrt(264) * density(04) * density(27) * density(34) 
  rrt(265) = rrt(265) * density(03) * density(27) * density(39) 
  rrt(266) = rrt(266) * density(05) * density(27) * density(39) 
  rrt(267) = rrt(267) * density(02) * density(27) * density(39) 
  rrt(268) = rrt(268) * density(04) * density(27) * density(39) 
  rrt(269) = rrt(269) * density(02) * density(15) 
  rrt(270) = rrt(270) * density(02) * density(16) 
  rrt(271) = rrt(271) * density(02) * density(17) 
  rrt(272) = rrt(272) * density(02) * density(18) 
  rrt(273) = rrt(273) * density(02) * density(19) 
  rrt(274) = rrt(274) * density(02) * density(20) 
  rrt(275) = rrt(275) * density(02) * density(21) 
  rrt(276) = rrt(276) * density(02) * density(22) 
  rrt(277) = rrt(277) * density(03) * density(15) 
  rrt(278) = rrt(278) * density(03) * density(16) 
  rrt(279) = rrt(279) * density(03) * density(17) 
  rrt(280) = rrt(280) * density(03) * density(18) 
  rrt(281) = rrt(281) * density(03) * density(19) 
  rrt(282) = rrt(282) * density(03) * density(20) 
  rrt(283) = rrt(283) * density(03) * density(21) 
  rrt(284) = rrt(284) * density(03) * density(22) 
  rrt(285) = rrt(285) * density(05) * density(15) 
  rrt(286) = rrt(286) * density(05) * density(16) 
  rrt(287) = rrt(287) * density(05) * density(17) 
  rrt(288) = rrt(288) * density(05) * density(18) 
  rrt(289) = rrt(289) * density(05) * density(19) 
  rrt(290) = rrt(290) * density(05) * density(20) 
  rrt(291) = rrt(291) * density(05) * density(21) 
  rrt(292) = rrt(292) * density(05) * density(22) 
  rrt(293) = rrt(293) * density(04) * density(15) 
  rrt(294) = rrt(294) * density(04) * density(16) 
  rrt(295) = rrt(295) * density(04) * density(17) 
  rrt(296) = rrt(296) * density(04) * density(18) 
  rrt(297) = rrt(297) * density(04) * density(19) 
  rrt(298) = rrt(298) * density(04) * density(20) 
  rrt(299) = rrt(299) * density(04) * density(21) 
  rrt(300) = rrt(300) * density(04) * density(22) 
  rrt(301) = rrt(301) * density(05) * density(09) 
  rrt(302) = rrt(302) * density(05) * density(10) 
  rrt(303) = rrt(303) * density(05) * density(11) 
  rrt(304) = rrt(304) * density(03) * density(09) 
  rrt(305) = rrt(305) * density(03) * density(10) 
  rrt(306) = rrt(306) * density(03) * density(11) 
  rrt(307) = rrt(307) * density(04) * density(09) 
  rrt(308) = rrt(308) * density(04) * density(10) 
  rrt(309) = rrt(309) * density(04) * density(11) 
  rrt(310) = rrt(310) * density(15)**2 
  rrt(311) = rrt(311) * density(15) * density(16) 
  rrt(312) = rrt(312) * density(15) * density(17) 
  rrt(313) = rrt(313) * density(15) * density(18) 
  rrt(314) = rrt(314) * density(15) * density(19) 
  rrt(315) = rrt(315) * density(15) * density(20) 
  rrt(316) = rrt(316) * density(15) * density(21) 
  rrt(317) = rrt(317) * density(03) * density(16) 
  rrt(318) = rrt(318) * density(16)**2 
  rrt(319) = rrt(319) * density(16) * density(17) 
  rrt(320) = rrt(320) * density(16) * density(18) 
  rrt(321) = rrt(321) * density(16) * density(19) 
  rrt(322) = rrt(322) * density(16) * density(20) 
  rrt(323) = rrt(323) * density(16) * density(21) 
  rrt(324) = rrt(324) * density(03) * density(17) 
  rrt(325) = rrt(325) * density(15) * density(17) 
  rrt(326) = rrt(326) * density(17)**2 
  rrt(327) = rrt(327) * density(17) * density(18) 
  rrt(328) = rrt(328) * density(17) * density(19) 
  rrt(329) = rrt(329) * density(17) * density(20) 
  rrt(330) = rrt(330) * density(17) * density(21) 
  rrt(331) = rrt(331) * density(03) * density(18) 
  rrt(332) = rrt(332) * density(15) * density(18) 
  rrt(333) = rrt(333) * density(16) * density(18) 
  rrt(334) = rrt(334) * density(18)**2 
  rrt(335) = rrt(335) * density(18) * density(19) 
  rrt(336) = rrt(336) * density(18) * density(20) 
  rrt(337) = rrt(337) * density(18) * density(21) 
  rrt(338) = rrt(338) * density(03) * density(19) 
  rrt(339) = rrt(339) * density(15) * density(19) 
  rrt(340) = rrt(340) * density(16) * density(19) 
  rrt(341) = rrt(341) * density(17) * density(19) 
  rrt(342) = rrt(342) * density(19)**2 
  rrt(343) = rrt(343) * density(19) * density(20) 
  rrt(344) = rrt(344) * density(19) * density(21) 
  rrt(345) = rrt(345) * density(03) * density(20) 
  rrt(346) = rrt(346) * density(15) * density(20) 
  rrt(347) = rrt(347) * density(16) * density(20) 
  rrt(348) = rrt(348) * density(17) * density(20) 
  rrt(349) = rrt(349) * density(18) * density(20) 
  rrt(350) = rrt(350) * density(20)**2 
  rrt(351) = rrt(351) * density(20) * density(21) 
  rrt(352) = rrt(352) * density(03) * density(21) 
  rrt(353) = rrt(353) * density(15) * density(21) 
  rrt(354) = rrt(354) * density(16) * density(21) 
  rrt(355) = rrt(355) * density(17) * density(21) 
  rrt(356) = rrt(356) * density(18) * density(21) 
  rrt(357) = rrt(357) * density(19) * density(21) 
  rrt(358) = rrt(358) * density(21)**2 
  rrt(359) = rrt(359) * density(03) * density(22) 
  rrt(360) = rrt(360) * density(15) * density(22) 
  rrt(361) = rrt(361) * density(16) * density(22) 
  rrt(362) = rrt(362) * density(17) * density(22) 
  rrt(363) = rrt(363) * density(18) * density(22) 
  rrt(364) = rrt(364) * density(19) * density(22) 
  rrt(365) = rrt(365) * density(20) * density(22) 
  rrt(366) = rrt(366) * density(09)**2 
  rrt(367) = rrt(367) * density(09) * density(10) 
  rrt(368) = rrt(368) * density(05) * density(10) 
  rrt(369) = rrt(369) * density(10)**2 
  rrt(370) = rrt(370) * density(05) * density(11) 
  rrt(371) = rrt(371) * density(09) * density(11) 
  rrt(372) = rrt(372) * density(03) * density(09) 
  rrt(373) = rrt(373) * density(09) * density(15) 
  rrt(374) = rrt(374) * density(09) * density(16) 
  rrt(375) = rrt(375) * density(09) * density(17) 
  rrt(376) = rrt(376) * density(09) * density(18) 
  rrt(377) = rrt(377) * density(09) * density(19) 
  rrt(378) = rrt(378) * density(09) * density(20) 
  rrt(379) = rrt(379) * density(09) * density(21) 
  rrt(380) = rrt(380) * density(03) * density(10) 
  rrt(381) = rrt(381) * density(10) * density(15) 
  rrt(382) = rrt(382) * density(10) * density(16) 
  rrt(383) = rrt(383) * density(10) * density(17) 
  rrt(384) = rrt(384) * density(10) * density(18) 
  rrt(385) = rrt(385) * density(10) * density(19) 
  rrt(386) = rrt(386) * density(10) * density(20) 
  rrt(387) = rrt(387) * density(10) * density(21) 
  rrt(388) = rrt(388) * density(03) * density(11) 
  rrt(389) = rrt(389) * density(11) * density(15) 
  rrt(390) = rrt(390) * density(11) * density(16) 
  rrt(391) = rrt(391) * density(11) * density(17) 
  rrt(392) = rrt(392) * density(11) * density(18) 
  rrt(393) = rrt(393) * density(11) * density(19) 
  rrt(394) = rrt(394) * density(11) * density(20) 
  rrt(395) = rrt(395) * density(11) * density(21) 
  rrt(396) = rrt(396) * density(05) * density(15) 
  rrt(397) = rrt(397) * density(05) * density(16) 
  rrt(398) = rrt(398) * density(05) * density(17) 
  rrt(399) = rrt(399) * density(05) * density(18) 
  rrt(400) = rrt(400) * density(05) * density(19) 
  rrt(401) = rrt(401) * density(05) * density(20) 
  rrt(402) = rrt(402) * density(05) * density(21) 
  rrt(403) = rrt(403) * density(05) * density(22) 
  rrt(404) = rrt(404) * density(09) * density(15) 
  rrt(405) = rrt(405) * density(09) * density(16) 
  rrt(406) = rrt(406) * density(09) * density(17) 
  rrt(407) = rrt(407) * density(09) * density(18) 
  rrt(408) = rrt(408) * density(09) * density(19) 
  rrt(409) = rrt(409) * density(09) * density(20) 
  rrt(410) = rrt(410) * density(09) * density(21) 
  rrt(411) = rrt(411) * density(09) * density(22) 
  rrt(412) = rrt(412) * density(10) * density(15) 
  rrt(413) = rrt(413) * density(10) * density(16) 
  rrt(414) = rrt(414) * density(10) * density(17) 
  rrt(415) = rrt(415) * density(10) * density(18) 
  rrt(416) = rrt(416) * density(10) * density(19) 
  rrt(417) = rrt(417) * density(10) * density(20) 
  rrt(418) = rrt(418) * density(10) * density(21) 
  rrt(419) = rrt(419) * density(10) * density(22) 
  rrt(420) = rrt(420) * density(03) * density(09) 
  rrt(421) = rrt(421) * density(09) * density(15) 
  rrt(422) = rrt(422) * density(09) * density(16) 
  rrt(423) = rrt(423) * density(09) * density(17) 
  rrt(424) = rrt(424) * density(09) * density(18) 
  rrt(425) = rrt(425) * density(09) * density(19) 
  rrt(426) = rrt(426) * density(09) * density(20) 
  rrt(427) = rrt(427) * density(03) * density(10) 
  rrt(428) = rrt(428) * density(10) * density(15) 
  rrt(429) = rrt(429) * density(10) * density(16) 
  rrt(430) = rrt(430) * density(10) * density(17) 
  rrt(431) = rrt(431) * density(10) * density(18) 
  rrt(432) = rrt(432) * density(10) * density(19) 
  rrt(433) = rrt(433) * density(10) * density(20) 
  rrt(434) = rrt(434) * density(03) * density(11) 
  rrt(435) = rrt(435) * density(11) * density(15) 
  rrt(436) = rrt(436) * density(11) * density(16) 
  rrt(437) = rrt(437) * density(11) * density(17) 
  rrt(438) = rrt(438) * density(11) * density(18) 
  rrt(439) = rrt(439) * density(11) * density(19) 
  rrt(440) = rrt(440) * density(11) * density(20) 
  rrt(441) = rrt(441) * density(05) * density(16) 
  rrt(442) = rrt(442) * density(05) * density(17) 
  rrt(443) = rrt(443) * density(05) * density(18) 
  rrt(444) = rrt(444) * density(05) * density(19) 
  rrt(445) = rrt(445) * density(05) * density(20) 
  rrt(446) = rrt(446) * density(05) * density(21) 
  rrt(447) = rrt(447) * density(05) * density(22) 
  rrt(448) = rrt(448) * density(09) * density(16) 
  rrt(449) = rrt(449) * density(09) * density(17) 
  rrt(450) = rrt(450) * density(09) * density(18) 
  rrt(451) = rrt(451) * density(09) * density(19) 
  rrt(452) = rrt(452) * density(09) * density(20) 
  rrt(453) = rrt(453) * density(09) * density(21) 
  rrt(454) = rrt(454) * density(09) * density(22) 
  rrt(455) = rrt(455) * density(10) * density(16) 
  rrt(456) = rrt(456) * density(10) * density(17) 
  rrt(457) = rrt(457) * density(10) * density(18) 
  rrt(458) = rrt(458) * density(10) * density(19) 
  rrt(459) = rrt(459) * density(10) * density(20) 
  rrt(460) = rrt(460) * density(10) * density(21) 
  rrt(461) = rrt(461) * density(10) * density(22) 
  rrt(462) = rrt(462) * density(25) 
  rrt(463) = rrt(463) * density(23) 
  rrt(464) = rrt(464) * density(24) 
  rrt(465) = rrt(465) * density(26) 
  rrt(466) = rrt(466) * density(25) 
  rrt(467) = rrt(467) * density(23) 
  rrt(468) = rrt(468) * density(24) 
  rrt(469) = rrt(469) * density(26) 
  rrt(470) = rrt(470) * density(22) 
  rrt(471) = rrt(471) * density(21) 
  rrt(472) = rrt(472) * density(20) 
  rrt(473) = rrt(473) * density(19) 
  rrt(474) = rrt(474) * density(18) 
  rrt(475) = rrt(475) * density(17) 
  rrt(476) = rrt(476) * density(16) 
  rrt(477) = rrt(477) * density(15) 
  rrt(478) = rrt(478) * density(11) 
  rrt(479) = rrt(479) * density(10) 
  rrt(480) = rrt(480) * density(09) 
  rrt(481) = rrt(481) * density(12) 
  rrt(482) = rrt(482) * density(08) * density(45) 
  rrt(483) = rrt(483) * density(40) 
  rrt(484) = rrt(484) * density(40) * density(45) 
  rrt(485) = rrt(485) * density(41) * density(45) 
  rrt(486) = rrt(486) * density(42) * density(45) 
  rrt(487) = rrt(487) * density(43)**2 
  rrt(488) = rrt(488) * density(44)**2 
  rrt(489) = rrt(489) * density(08) * density(45)**2 
  rrt(490) = rrt(490) * density(07) * density(45) 
  rrt(491) = rrt(491) * density(06) * density(45) 
  rrt(492) = rrt(492) * density(02) * density(45) 
  rrt(493) = rrt(493) * density(04) * density(45) 
  rrt(494) = rrt(494) * density(02) * density(43) 
  rrt(495) = rrt(495) * density(04) * density(44) 
  rrt(496) = rrt(496) * density(14) * density(45) 
  rrt(497) = rrt(497) * density(13) * density(45) 
  rrt(498) = rrt(498) * density(14) * density(43) 
  rrt(499) = rrt(499) * density(13) * density(43) 
  rrt(500) = rrt(500) * density(12) * density(42) 
  rrt(501) = rrt(501) * density(15) * density(45)**2 
  rrt(502) = rrt(502) * density(16) * density(45)**2 
  rrt(503) = rrt(503) * density(17) * density(45)**2 
  rrt(504) = rrt(504) * density(18) * density(45)**2 
  rrt(505) = rrt(505) * density(19) * density(45)**2 
  rrt(506) = rrt(506) * density(20) * density(45)**2 
  rrt(507) = rrt(507) * density(21) * density(45)**2 
  rrt(508) = rrt(508) * density(22) * density(45)**2 
  rrt(509) = rrt(509) * density(25) * density(45)**2 
  rrt(510) = rrt(510) * density(23) * density(45)**2 
  rrt(511) = rrt(511) * density(24) * density(45)**2 
  rrt(512) = rrt(512) * density(26) * density(45)**2 
  rrt(513) = rrt(513) * density(03) * density(45)**2 
  rrt(514) = rrt(514) * density(09) * density(45)**2 
  rrt(515) = rrt(515) * density(10) * density(45)**2 
  rrt(516) = rrt(516) * density(11) * density(45)**2 
  rrt(517) = rrt(517) * density(12) * density(45)**2 
  rrt(518) = rrt(518) * density(05) * density(45)**2 
  ydot(01) = +rrt(005)+rrt(007)+rrt(008)-rrt(010)+rrt(023)+rrt(024)+rrt(048)+rrt(049)+rrt(050)+rrt(051)+rrt(055)+rrt(056)+rrt(059)&
             +rrt(060)+rrt(061)+rrt(062)-rrt(063)-rrt(064)-rrt(065)-rrt(066)-rrt(067)-rrt(068)-rrt(069)-rrt(070)-rrt(071)-rrt(072)&
             -rrt(073)-rrt(074)-rrt(075)-rrt(076)-rrt(077)-rrt(078)-rrt(079)-rrt(080)-rrt(081)-rrt(082)-rrt(083)-rrt(084)-rrt(085)&
             -rrt(086)+rrt(132)+rrt(133)+rrt(136)+rrt(146)+rrt(147)+rrt(179)+rrt(240)+rrt(241)-rrt(244)-rrt(245) 
  ydot(02) = +rrt(002)-rrt(003)+rrt(023)+  2.d0 * rrt(025)+rrt(047)+rrt(052)+  2.d0 * rrt(063)+rrt(064)+rrt(065)+rrt(066)+rrt(067)&
             +rrt(068)+  2.d0 * rrt(070)+rrt(074)+rrt(076)+rrt(083)+rrt(084)+rrt(088)-rrt(091)+rrt(092)-rrt(095)-rrt(096)+rrt(108)&
             +rrt(110)+rrt(111)+  2.d0 * rrt(117)+rrt(118)+rrt(120)+rrt(121)+rrt(124)+rrt(134)-rrt(138)+  2.d0 * rrt(151)+rrt(153)&
             +rrt(160)+rrt(170)-rrt(171)-rrt(172)+rrt(173)-rrt(174)-rrt(175)-rrt(176)-rrt(177)-rrt(178)-  2.d0 * rrt(179)+rrt(180)&
             +rrt(188)+rrt(189)+rrt(192)-rrt(193)-  2.d0 * rrt(202)-  2.d0 * rrt(203)-  2.d0 * rrt(204)-  2.d0 * rrt(205)&
             -  2.d0 * rrt(206)-  2.d0 * rrt(207)-  2.d0 * rrt(208)-  2.d0 * rrt(209)-  2.d0 * rrt(210)-  2.d0 * rrt(211)-rrt(212)&
             -rrt(213)-rrt(216)-rrt(217)+rrt(229)+rrt(230)-rrt(231)-rrt(233)-rrt(492)-rrt(494) 
  ydot(03) = -rrt(002)-rrt(023)-rrt(024)-rrt(025)-rrt(026)-rrt(027)-rrt(028)-rrt(029)-rrt(030)-rrt(031)-rrt(032)-rrt(033)-rrt(034)&
             -rrt(035)-rrt(036)-rrt(037)-rrt(038)-rrt(039)-rrt(040)-rrt(041)-rrt(042)-rrt(043)-rrt(044)-rrt(045)-rrt(046)+rrt(066)&
             +  2.d0 * rrt(069)+rrt(070)+rrt(082)+rrt(085)+rrt(086)+rrt(091)+rrt(094)+rrt(095)+  2.d0 * rrt(096)+rrt(097)-rrt(106)&
             -rrt(111)+rrt(116)-rrt(117)-rrt(118)+rrt(127)+rrt(129)+rrt(130)+rrt(131)+rrt(132)+rrt(137)+rrt(138)+rrt(139)+rrt(140)&
             +rrt(141)+rrt(142)+rrt(143)+rrt(144)+rrt(145)+rrt(146)+rrt(148)+rrt(151)+rrt(152)+rrt(155)-rrt(157)+rrt(164)-rrt(167)&
             +rrt(168)+rrt(171)+rrt(172)+rrt(174)+rrt(190)+rrt(191)+rrt(202)+rrt(209)+rrt(224)+rrt(226)-rrt(232)-rrt(234)+rrt(237)&
             +  2.d0 * rrt(238)+rrt(239)+rrt(257)+rrt(258)+rrt(259)+rrt(260)+  2.d0 * rrt(261)+  2.d0 * rrt(262)+  2.d0 * rrt(263)&
             +  2.d0 * rrt(264)+rrt(265)+rrt(266)+rrt(267)+rrt(268)+rrt(269)+rrt(277)+rrt(285)+rrt(293)+rrt(310)+rrt(311)+rrt(312)&
             +rrt(313)+rrt(314)+rrt(315)+rrt(316)-rrt(317)-rrt(324)-rrt(331)-rrt(338)-rrt(345)-rrt(352)-rrt(359)-rrt(372)-rrt(380)&
             -rrt(388)+rrt(396)+rrt(404)+rrt(412)-rrt(420)-rrt(427)-rrt(434)+rrt(441)+rrt(448)+rrt(455)+rrt(462)+rrt(463)+rrt(464)&
             +rrt(465)+rrt(477)+rrt(487)+rrt(494)+rrt(498)+rrt(499)-rrt(513) 
  ydot(04) = -rrt(005)+rrt(008)+  2.d0 * rrt(009)+rrt(010)+rrt(047)+rrt(049)+rrt(051)+rrt(053)+rrt(056)+rrt(057)+rrt(060)&
             +  2.d0 * rrt(071)+rrt(072)+  3.d0 * rrt(073)+rrt(074)+rrt(075)+  2.d0 * rrt(076)+  2.d0 * rrt(077)+rrt(078)&
             +  2.d0 * rrt(079)+rrt(080)+rrt(082)+rrt(090)+rrt(093)+rrt(098)+rrt(099)+rrt(100)-rrt(101)+rrt(102)-rrt(103)+rrt(104)&
             +rrt(106)+rrt(107)+rrt(114)-rrt(118)+  2.d0 * rrt(119)+rrt(122)+rrt(126)+  2.d0 * rrt(127)-rrt(134)+  2.d0 * rrt(144)&
             +rrt(152)-rrt(153)-rrt(160)-rrt(170)+  2.d0 * rrt(171)+rrt(173)+rrt(174)+rrt(175)+rrt(176)+rrt(177)+rrt(178)-rrt(180)&
             -rrt(181)-rrt(182)+rrt(183)+rrt(184)+  2.d0 * rrt(185)+  2.d0 * rrt(186)+  2.d0 * rrt(187)+  2.d0 * rrt(191)+rrt(192)&
             +rrt(195)+rrt(196)+rrt(197)+rrt(198)+rrt(200)-  2.d0 * rrt(214)-  2.d0 * rrt(215)-rrt(216)-rrt(217)-rrt(218)-rrt(219)&
             -rrt(220)-rrt(221)+  3.d0 * rrt(235)+  2.d0 * rrt(236)+rrt(237)+rrt(238)-rrt(240)+rrt(241)+rrt(242)+  2.d0 * rrt(243)&
             -rrt(244)+  2.d0 * rrt(246)+rrt(247)+  2.d0 * rrt(248)+rrt(249)+rrt(250)+rrt(251)+rrt(252)+rrt(257)+rrt(258)+rrt(259)&
             +rrt(260)+rrt(261)+rrt(262)+rrt(263)+rrt(264)-rrt(493)-rrt(495) 
  ydot(05) = -rrt(007)-rrt(008)-rrt(009)-rrt(010)-rrt(011)-rrt(012)-rrt(013)-rrt(014)-rrt(015)-rrt(016)-rrt(017)-rrt(018)-rrt(019)&
             -rrt(020)-rrt(021)+rrt(052)+rrt(058)+rrt(059)+rrt(060)+rrt(072)+rrt(081)+rrt(089)-rrt(090)-rrt(093)-rrt(102)+rrt(103)&
             -rrt(104)+rrt(105)-rrt(107)-rrt(108)-rrt(114)-rrt(119)-rrt(122)-rrt(126)-rrt(127)-rrt(144)+rrt(172)+rrt(180)+rrt(181)&
             +rrt(182)-rrt(183)-rrt(184)-rrt(185)-rrt(186)-rrt(187)+rrt(190)+rrt(201)-rrt(212)-rrt(213)+rrt(214)+rrt(215)-rrt(222)&
             -rrt(223)+rrt(236)+rrt(239)+rrt(240)+rrt(247)+rrt(248)+rrt(249)+rrt(250)+rrt(251)+rrt(252)+  2.d0 * rrt(253)&
             +  2.d0 * rrt(254)+  2.d0 * rrt(255)+  2.d0 * rrt(256)+rrt(265)+rrt(266)+rrt(267)+rrt(268)+rrt(301)+rrt(304)+rrt(307)&
             +rrt(366)+rrt(367)-rrt(368)-rrt(370)+rrt(372)+rrt(373)+rrt(374)+rrt(375)+rrt(376)+rrt(377)+rrt(378)+rrt(379)-rrt(396)&
             -rrt(397)-rrt(398)-rrt(399)-rrt(400)-rrt(401)-rrt(402)-rrt(403)+rrt(420)+rrt(421)+rrt(422)+rrt(423)+rrt(424)+rrt(425)&
             +rrt(426)-rrt(441)-rrt(442)-rrt(443)-rrt(444)-rrt(445)-rrt(446)-rrt(447)+rrt(480)+rrt(481)+rrt(488)+rrt(495)-rrt(518) 
  ydot(06) = -rrt(047)-rrt(048)-rrt(049)+rrt(053)+rrt(058)+rrt(062)+rrt(075)+rrt(077)+rrt(087)-rrt(099)+rrt(109)+rrt(113)+rrt(118)&
             +rrt(122)+rrt(123)+rrt(126)+rrt(134)+rrt(153)+rrt(160)+rrt(170)-rrt(173)-rrt(174)+rrt(175)+rrt(176)+rrt(177)+rrt(178)&
             -rrt(180)+rrt(181)-rrt(184)-  2.d0 * rrt(188)-rrt(189)-  2.d0 * rrt(190)-  2.d0 * rrt(191)-rrt(192)+  2.d0 * rrt(193)&
             +rrt(194)+rrt(195)-rrt(199)+rrt(201)+rrt(216)+rrt(217)-rrt(218)-rrt(219)-rrt(222)-rrt(223)-rrt(491) 
  ydot(07) = -rrt(050)-rrt(051)-rrt(052)-rrt(053)+rrt(057)+rrt(061)+rrt(078)+rrt(079)+rrt(081)-rrt(100)+rrt(112)+rrt(115)+rrt(123)&
             +rrt(152)-rrt(171)-rrt(172)-rrt(181)+rrt(182)-rrt(183)+rrt(184)+rrt(188)-rrt(189)-rrt(193)-  2.d0 * rrt(194)-rrt(195)&
             -rrt(196)-rrt(197)-rrt(198)+  2.d0 * rrt(199)+rrt(200)+rrt(212)+rrt(213)+rrt(218)+rrt(219)-rrt(220)-rrt(221)-rrt(490) 
  ydot(08) = -rrt(055)-rrt(056)-rrt(057)-rrt(058)-rrt(059)-rrt(060)-rrt(061)-rrt(062)+rrt(080)-rrt(087)-rrt(088)-rrt(089)-rrt(094)&
             -rrt(098)-rrt(105)-rrt(109)-rrt(110)-rrt(112)-rrt(113)-rrt(115)-rrt(116)-rrt(123)-rrt(152)-rrt(182)+rrt(183)+rrt(189)&
             +rrt(194)+rrt(196)+rrt(197)+rrt(198)-rrt(199)-rrt(200)-rrt(201)+rrt(220)+rrt(221)+rrt(222)+rrt(223)+rrt(242)+rrt(243)&
             -rrt(482)+rrt(483)-rrt(489)+rrt(500) 
  ydot(09) = +rrt(011)-rrt(176)-rrt(196)-rrt(301)+rrt(302)-rrt(304)+rrt(305)-rrt(307)+rrt(308)-  2.d0 * rrt(366)-rrt(367)&
             +  2.d0 * rrt(368)+rrt(369)+rrt(370)-rrt(371)-rrt(372)-rrt(373)-rrt(374)-rrt(375)-rrt(376)-rrt(377)-rrt(378)-rrt(379)&
             +rrt(380)+rrt(381)+rrt(382)+rrt(383)+rrt(384)+rrt(385)+rrt(386)+rrt(387)+rrt(396)+rrt(397)+rrt(398)+rrt(399)+rrt(400)&
             +rrt(401)+rrt(402)+rrt(403)-rrt(404)-rrt(405)-rrt(406)-rrt(407)-rrt(408)-rrt(409)-rrt(410)-rrt(411)-rrt(420)-rrt(421)&
             -rrt(422)-rrt(423)-rrt(424)-rrt(425)-rrt(426)+rrt(427)+rrt(428)+rrt(429)+rrt(430)+rrt(431)+rrt(432)+rrt(433)+rrt(441)&
             +rrt(442)+rrt(443)+rrt(444)+rrt(445)+rrt(446)+rrt(447)-rrt(448)-rrt(449)-rrt(450)-rrt(451)-rrt(452)-rrt(453)-rrt(454)&
             +rrt(479)-rrt(480)-rrt(514) 
  ydot(10) = +rrt(012)-rrt(177)-rrt(197)-rrt(302)+rrt(303)-rrt(305)+rrt(306)-rrt(308)+rrt(309)+rrt(366)-rrt(367)-rrt(368)&
             -  2.d0 * rrt(369)+rrt(370)+  2.d0 * rrt(371)-rrt(380)-rrt(381)-rrt(382)-rrt(383)-rrt(384)-rrt(385)-rrt(386)-rrt(387)&
             +rrt(388)+rrt(389)+rrt(390)+rrt(391)+rrt(392)+rrt(393)+rrt(394)+rrt(395)+rrt(404)+rrt(405)+rrt(406)+rrt(407)+rrt(408)&
             +rrt(409)+rrt(410)+rrt(411)-rrt(412)-rrt(413)-rrt(414)-rrt(415)-rrt(416)-rrt(417)-rrt(418)-rrt(419)-rrt(427)-rrt(428)&
             -rrt(429)-rrt(430)-rrt(431)-rrt(432)-rrt(433)+rrt(434)+rrt(435)+rrt(436)+rrt(437)+rrt(438)+rrt(439)+rrt(440)+rrt(448)&
             +rrt(449)+rrt(450)+rrt(451)+rrt(452)+rrt(453)+rrt(454)-rrt(455)-rrt(456)-rrt(457)-rrt(458)-rrt(459)-rrt(460)-rrt(461)&
             +rrt(478)-rrt(479)-rrt(515) 
  ydot(11) = +rrt(013)-rrt(178)-rrt(198)-rrt(303)-rrt(306)-rrt(309)+rrt(367)+rrt(369)-rrt(370)-rrt(371)-rrt(388)-rrt(389)-rrt(390)&
             -rrt(391)-rrt(392)-rrt(393)-rrt(394)-rrt(395)+rrt(412)+rrt(413)+rrt(414)+rrt(415)+rrt(416)+rrt(417)+rrt(418)+rrt(419)&
             -rrt(434)-rrt(435)-rrt(436)-rrt(437)-rrt(438)-rrt(439)-rrt(440)+rrt(455)+rrt(456)+rrt(457)+rrt(458)+rrt(459)+rrt(460)&
             +rrt(461)-rrt(478)-rrt(516) 
  ydot(12) = +rrt(014)+rrt(015)+rrt(016)+rrt(017)+rrt(018)+rrt(019)+rrt(020)+rrt(021)-rrt(175)-rrt(481)-rrt(500)-rrt(517) 
  ydot(13) = +rrt(002)+rrt(064)-rrt(120)-rrt(121)-rrt(122)-rrt(123)+rrt(125)+rrt(228)-rrt(229)-rrt(497)-rrt(499) 
  ydot(14) = +rrt(003)+rrt(065)-rrt(124)-rrt(125)-rrt(126)+rrt(138)-rrt(228)-rrt(230)-rrt(496)-rrt(498) 
  ydot(15) = +rrt(026)+rrt(027)+rrt(149)-rrt(158)-rrt(269)+rrt(270)-rrt(277)+rrt(278)-rrt(285)+rrt(286)-rrt(293)+rrt(294)&
             -  2.d0 * rrt(310)-rrt(311)-rrt(312)-rrt(313)-rrt(314)-rrt(315)-rrt(316)+  2.d0 * rrt(317)+rrt(318)+rrt(319)+rrt(320)&
             +rrt(321)+rrt(322)+rrt(323)+rrt(324)-rrt(325)+rrt(331)-rrt(332)+rrt(338)-rrt(339)+rrt(345)-rrt(346)+rrt(352)-rrt(353)&
             +rrt(359)-rrt(360)+rrt(372)-rrt(373)+rrt(380)-rrt(381)+rrt(388)-rrt(389)-rrt(396)+rrt(397)-rrt(404)+rrt(405)-rrt(412)&
             +rrt(413)-rrt(421)-rrt(428)-rrt(435)+rrt(442)+rrt(449)+rrt(456)+rrt(476)-rrt(477)-rrt(501) 
  ydot(16) = +rrt(028)+rrt(150)-rrt(159)-rrt(270)+rrt(271)-rrt(278)+rrt(279)-rrt(286)+rrt(287)-rrt(294)+rrt(295)+rrt(310)-rrt(311)&
             -rrt(317)-  2.d0 * rrt(318)-rrt(319)-rrt(320)-rrt(321)-rrt(322)-rrt(323)+rrt(324)+  2.d0 * rrt(325)+rrt(326)+rrt(327)&
             +rrt(328)+rrt(329)+rrt(330)+rrt(332)-rrt(333)+rrt(339)-rrt(340)+rrt(346)-rrt(347)+rrt(353)-rrt(354)+rrt(360)-rrt(361)&
             +rrt(373)-rrt(374)+rrt(381)-rrt(382)+rrt(389)-rrt(390)-rrt(397)+rrt(398)-rrt(405)+rrt(406)-rrt(413)+rrt(414)+rrt(420)&
             -rrt(422)+rrt(427)-rrt(429)+rrt(434)-rrt(436)-rrt(441)+rrt(443)-rrt(448)+rrt(450)-rrt(455)+rrt(457)+rrt(475)-rrt(476)&
             -rrt(502) 
  ydot(17) = +rrt(029)-rrt(271)+rrt(272)-rrt(279)+rrt(280)-rrt(287)+rrt(288)-rrt(295)+rrt(296)+rrt(311)-rrt(312)+rrt(318)-rrt(319)&
             -rrt(324)-rrt(325)-  2.d0 * rrt(326)-rrt(327)-rrt(328)-rrt(329)-rrt(330)+rrt(331)+rrt(332)+  2.d0 * rrt(333)+rrt(334)&
             +rrt(335)+rrt(336)+rrt(337)+rrt(340)-rrt(341)+rrt(347)-rrt(348)+rrt(354)-rrt(355)+rrt(361)-rrt(362)+rrt(374)-rrt(375)&
             +rrt(382)-rrt(383)+rrt(390)-rrt(391)-rrt(398)+rrt(399)-rrt(406)+rrt(407)-rrt(414)+rrt(415)+rrt(421)-rrt(423)+rrt(428)&
             -rrt(430)+rrt(435)-rrt(437)-rrt(442)+rrt(444)-rrt(449)+rrt(451)-rrt(456)+rrt(458)+rrt(474)-rrt(475)-rrt(503) 
  ydot(18) = +rrt(030)-rrt(272)+rrt(273)-rrt(280)+rrt(281)-rrt(288)+rrt(289)-rrt(296)+rrt(297)+rrt(312)-rrt(313)+rrt(319)-rrt(320)&
             +rrt(326)-rrt(327)-rrt(331)-rrt(332)-rrt(333)-  2.d0 * rrt(334)-rrt(335)-rrt(336)-rrt(337)+rrt(338)+rrt(339)+rrt(340)&
             +  2.d0 * rrt(341)+rrt(342)+rrt(343)+rrt(344)+rrt(348)-rrt(349)+rrt(355)-rrt(356)+rrt(362)-rrt(363)+rrt(375)-rrt(376)&
             +rrt(383)-rrt(384)+rrt(391)-rrt(392)-rrt(399)+rrt(400)-rrt(407)+rrt(408)-rrt(415)+rrt(416)+rrt(422)-rrt(424)+rrt(429)&
             -rrt(431)+rrt(436)-rrt(438)-rrt(443)+rrt(445)-rrt(450)+rrt(452)-rrt(457)+rrt(459)+rrt(473)-rrt(474)-rrt(504) 
  ydot(19) = +rrt(031)-rrt(273)+rrt(274)-rrt(281)+rrt(282)-rrt(289)+rrt(290)-rrt(297)+rrt(298)+rrt(313)-rrt(314)+rrt(320)-rrt(321)&
             +rrt(327)-rrt(328)+rrt(334)-rrt(335)-rrt(338)-rrt(339)-rrt(340)-rrt(341)-  2.d0 * rrt(342)-rrt(343)-rrt(344)+rrt(345)&
             +rrt(346)+rrt(347)+rrt(348)+  2.d0 * rrt(349)+rrt(350)+rrt(351)+rrt(356)-rrt(357)+rrt(363)-rrt(364)+rrt(376)-rrt(377)&
             +rrt(384)-rrt(385)+rrt(392)-rrt(393)-rrt(400)+rrt(401)-rrt(408)+rrt(409)-rrt(416)+rrt(417)+rrt(423)-rrt(425)+rrt(430)&
             -rrt(432)+rrt(437)-rrt(439)-rrt(444)+rrt(446)-rrt(451)+rrt(453)-rrt(458)+rrt(460)+rrt(472)-rrt(473)-rrt(505) 
  ydot(20) = +rrt(032)-rrt(148)+rrt(157)-rrt(274)+rrt(275)-rrt(282)+rrt(283)-rrt(290)+rrt(291)-rrt(298)+rrt(299)+rrt(314)-rrt(315)&
             +rrt(321)-rrt(322)+rrt(328)-rrt(329)+rrt(335)-rrt(336)+rrt(342)-rrt(343)-rrt(345)-rrt(346)-rrt(347)-rrt(348)-rrt(349)&
             -  2.d0 * rrt(350)-rrt(351)+rrt(352)+rrt(353)+rrt(354)+rrt(355)+rrt(356)+  2.d0 * rrt(357)+rrt(358)+rrt(364)-rrt(365)&
             +rrt(377)-rrt(378)+rrt(385)-rrt(386)+rrt(393)-rrt(394)-rrt(401)+rrt(402)-rrt(409)+rrt(410)-rrt(417)+rrt(418)+rrt(424)&
             -rrt(426)+rrt(431)-rrt(433)+rrt(438)-rrt(440)-rrt(445)+rrt(447)-rrt(452)+rrt(454)-rrt(459)+rrt(461)+rrt(471)-rrt(472)&
             -rrt(506) 
  ydot(21) = +rrt(033)-rrt(149)+rrt(158)-rrt(275)+rrt(276)-rrt(283)+rrt(284)-rrt(291)+rrt(292)-rrt(299)+rrt(300)+rrt(315)-rrt(316)&
             +rrt(322)-rrt(323)+rrt(329)-rrt(330)+rrt(336)-rrt(337)+rrt(343)-rrt(344)+rrt(350)-rrt(351)-rrt(352)-rrt(353)-rrt(354)&
             -rrt(355)-rrt(356)-rrt(357)-  2.d0 * rrt(358)+rrt(359)+rrt(360)+rrt(361)+rrt(362)+rrt(363)+rrt(364)+  2.d0 * rrt(365)&
             +rrt(378)-rrt(379)+rrt(386)-rrt(387)+rrt(394)-rrt(395)-rrt(402)+rrt(403)-rrt(410)+rrt(411)-rrt(418)+rrt(419)+rrt(425)&
             +rrt(432)+rrt(439)-rrt(446)-rrt(453)-rrt(460)+rrt(470)-rrt(471)-rrt(507) 
  ydot(22) = +rrt(034)-rrt(150)+rrt(159)-rrt(276)-rrt(284)-rrt(292)-rrt(300)+rrt(316)+rrt(323)+rrt(330)+rrt(337)+rrt(344)+rrt(351)&
             +rrt(358)-rrt(359)-rrt(360)-rrt(361)-rrt(362)-rrt(363)-rrt(364)-rrt(365)+rrt(379)+rrt(387)+rrt(395)-rrt(403)-rrt(411)&
             -rrt(419)+rrt(426)+rrt(433)+rrt(440)-rrt(447)-rrt(454)-rrt(461)-rrt(470)-rrt(508) 
  ydot(23) = +rrt(041)+rrt(042)+rrt(043)-rrt(127)-rrt(128)-rrt(129)-rrt(130)-rrt(131)-  2.d0 * rrt(132)-  2.d0 * rrt(133)-rrt(134)&
             -rrt(135)-rrt(136)-rrt(146)-rrt(147)+rrt(161)+rrt(165)-rrt(226)-rrt(463)-rrt(467)-rrt(510) 
  ydot(24) = +rrt(038)+rrt(039)+rrt(040)+rrt(068)+rrt(128)+rrt(140)+rrt(148)+rrt(149)+rrt(150)-rrt(154)-rrt(155)-rrt(156)-rrt(157)&
             -rrt(158)-rrt(159)-rrt(160)-rrt(161)-rrt(162)-rrt(163)-rrt(164)+rrt(166)+rrt(167)+rrt(169)+rrt(205)+rrt(206)+rrt(207)&
             +rrt(208)-rrt(225)+rrt(227)-rrt(464)+rrt(466)+rrt(467)+rrt(469)-rrt(511) 
  ydot(25) = +rrt(035)+rrt(036)+rrt(037)+rrt(067)-rrt(092)-rrt(136)-rrt(137)-rrt(138)-rrt(139)-  2.d0 * rrt(140)-  2.d0 * rrt(141)&
             -rrt(142)-rrt(143)-rrt(144)-rrt(145)-rrt(146)-rrt(147)-rrt(148)-rrt(149)-rrt(150)-  2.d0 * rrt(151)-rrt(152)-rrt(153)&
             +rrt(154)+rrt(156)+rrt(157)+rrt(158)+rrt(159)+rrt(162)-rrt(164)+rrt(167)+rrt(203)+rrt(204)+rrt(210)+rrt(211)-rrt(224)&
             +rrt(225)-rrt(462)-rrt(466)-rrt(509) 
  ydot(26) = +rrt(044)+rrt(045)+rrt(046)+rrt(135)+rrt(141)+rrt(163)+rrt(164)-rrt(165)-rrt(166)-rrt(167)-rrt(168)-rrt(169)-rrt(170)&
             -rrt(227)-rrt(465)-rrt(469)-rrt(512) 
  ydot(27) = +rrt(010)-rrt(235)-rrt(236)-rrt(237)-rrt(238)-rrt(239)-rrt(240)-rrt(241)-rrt(242)-rrt(243)+rrt(244)+rrt(245)-rrt(246)&
             -rrt(247)-rrt(248)-rrt(249)-rrt(250)-rrt(251)-rrt(252)-rrt(253)-rrt(254)-rrt(255)-rrt(256)-rrt(257)-rrt(258)-rrt(259)&
             -rrt(260)-rrt(261)-rrt(262)-rrt(263)-rrt(264)-rrt(265)-rrt(266)-rrt(267)-rrt(268) 
  ydot(28) = +rrt(005)+rrt(008)+rrt(061)-rrt(098)-rrt(099)-rrt(100)-rrt(101)-rrt(102)+rrt(103)+rrt(245)-rrt(246) 
  ydot(29) = +rrt(007)+rrt(062)-rrt(071)+rrt(101)+rrt(102)-rrt(103)-rrt(104)-rrt(105)-rrt(106)-rrt(235)-rrt(245)-rrt(247)-rrt(249)&
             -rrt(250)-rrt(251)-rrt(252) 
  ydot(30) = -rrt(072)-rrt(073)+rrt(104)+rrt(108)-rrt(236)-rrt(248)-rrt(253)-rrt(254)-rrt(255)-rrt(256) 
  ydot(31) = +rrt(023)+rrt(049)+rrt(060)-rrt(083)-rrt(084)-rrt(087)-rrt(088)-rrt(089)-rrt(090)+rrt(091)+rrt(096)-rrt(233)-rrt(234) 
  ydot(32) = +rrt(024)-rrt(063)-rrt(064)-rrt(065)-rrt(085)-rrt(086)-rrt(091)-rrt(092)-rrt(093)-rrt(094)+rrt(095)+rrt(097)+rrt(132)&
             +rrt(146)+rrt(179)-rrt(231)-rrt(232)+rrt(233)-rrt(237)-rrt(257)-rrt(258)-rrt(259)-rrt(260) 
  ydot(33) = -rrt(066)-rrt(067)-rrt(068)+rrt(092)-rrt(095)+rrt(231)+rrt(234) 
  ydot(34) = -rrt(069)-rrt(070)-rrt(096)-rrt(097)+rrt(133)+rrt(136)+rrt(147)+rrt(232)-rrt(238)-rrt(261)-rrt(262)-rrt(263)-rrt(264) 
  ydot(35) = +rrt(048)+rrt(051)+rrt(059)-rrt(074)+rrt(090)+rrt(099)-rrt(107)-rrt(108)-rrt(109)-rrt(110)-rrt(111) 
  ydot(36) = +rrt(050)+rrt(056)-rrt(075)-rrt(076)+rrt(087)+rrt(100)+rrt(107)-rrt(112)-rrt(113)-rrt(114) 
  ydot(37) = +rrt(055)-rrt(077)-rrt(078)+rrt(088)+rrt(094)+rrt(098)+rrt(105)+rrt(109)+rrt(112)+rrt(114)-rrt(115)-rrt(242) 
  ydot(38) = -rrt(079)-rrt(080)-rrt(081)+rrt(110)+rrt(113)+rrt(115)+rrt(116)-rrt(243) 
  ydot(39) = -rrt(082)+rrt(089)+rrt(093)+rrt(106)+rrt(111)-rrt(116)-rrt(239)-rrt(265)-rrt(266)-rrt(267)-rrt(268) 
  ydot(40) = +rrt(482)-rrt(483)-rrt(484) 
  ydot(41) = +rrt(484)-rrt(485)+rrt(489)+rrt(490) 
  ydot(42) = +rrt(485)-rrt(486)+rrt(491)-rrt(500) 
  ydot(43) = +rrt(486)-  2.d0 * rrt(487)+rrt(492)-rrt(494)+rrt(496)+rrt(497)-rrt(498)-rrt(499)+  2.d0 * rrt(501)+  2.d0 * rrt(502)&
             +  2.d0 * rrt(503)+  2.d0 * rrt(504)+  2.d0 * rrt(505)+  2.d0 * rrt(506)+  2.d0 * rrt(507)+  2.d0 * rrt(508)&
             +  2.d0 * rrt(509)+  2.d0 * rrt(510)+  2.d0 * rrt(511)+  2.d0 * rrt(512)+  2.d0 * rrt(513) 
  ydot(44) = +rrt(484)+rrt(485)+rrt(486)-  2.d0 * rrt(488)+rrt(489)+rrt(493)-rrt(495)+  2.d0 * rrt(514)+  2.d0 * rrt(515)&
             +  2.d0 * rrt(516)+  2.d0 * rrt(517)+  2.d0 * rrt(518) 
  ydot(45) = -rrt(482)+rrt(483)-rrt(484)-rrt(485)-rrt(486)+  2.d0 * rrt(487)+  2.d0 * rrt(488)-  2.d0 * rrt(489)-rrt(490)-rrt(491)&
             -rrt(492)-rrt(493)+rrt(494)+rrt(495)-rrt(496)-rrt(497)+rrt(498)+rrt(499)+rrt(500)-  2.d0 * rrt(501)-  2.d0 * rrt(502)&
             -  2.d0 * rrt(503)-  2.d0 * rrt(504)-  2.d0 * rrt(505)-  2.d0 * rrt(506)-  2.d0 * rrt(507)-  2.d0 * rrt(508)&
             -  2.d0 * rrt(509)-  2.d0 * rrt(510)-  2.d0 * rrt(511)-  2.d0 * rrt(512)-  2.d0 * rrt(513)-  2.d0 * rrt(514)&
             -  2.d0 * rrt(515)-  2.d0 * rrt(516)-  2.d0 * rrt(517)-  2.d0 * rrt(518) 
  if( ldensity_constant ) where( density_constant(:) ) ydot(1:species_max) = 0.0d0
  ydot(46) = 0.0d0
  if( lgas_heating ) then
    ydot(46) = ( ZDPlasKin_cfg(14)/k_B + ydot(46) ) / ( sum(density(1:species_max)) - density(species_electrons) ) &
            + eV_to_K * ZDPlasKin_cfg(11) * density(species_electrons)
    ydot(46) = ydot(46) * ZDPlasKin_cfg(13)
  endif
  return
end subroutine ZDPlasKin_fex
!-----------------------------------------------------------------------------------------------------------------------------------
!
! reaction jacobian
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_jex(neq,t,y,ml,mu,pd,nrpd)
  implicit none
  integer,          intent(in)  :: neq, ml, mu, nrpd
  double precision, intent(in)  :: t, y(neq)
  double precision, intent(out) :: pd(nrpd,neq)
  integer                       :: i
  if( lgas_heating ) ZDPlasKin_cfg(1) = y(46)
  density(:) = y(1:species_max)
  call ZDPlasKin_reac_rates(t)
  pd(02,01) = pd(02,01) + rrt(002) * density(03) 
  pd(02,03) = pd(02,03) + rrt(002) * density(01) 
  pd(03,01) = pd(03,01) - rrt(002) * density(03) 
  pd(03,03) = pd(03,03) - rrt(002) * density(01) 
  pd(13,01) = pd(13,01) + rrt(002) * density(03) 
  pd(13,03) = pd(13,03) + rrt(002) * density(01) 
  pd(02,01) = pd(02,01) - rrt(003) * density(02) 
  pd(02,02) = pd(02,02) - rrt(003) * density(01) 
  pd(14,01) = pd(14,01) + rrt(003) * density(02) 
  pd(14,02) = pd(14,02) + rrt(003) * density(01) 
  pd(01,01) = pd(01,01) + rrt(005) * density(04) 
  pd(01,04) = pd(01,04) + rrt(005) * density(01) 
  pd(04,01) = pd(04,01) - rrt(005) * density(04) 
  pd(04,04) = pd(04,04) - rrt(005) * density(01) 
  pd(28,01) = pd(28,01) + rrt(005) * density(04) 
  pd(28,04) = pd(28,04) + rrt(005) * density(01) 
  pd(01,01) = pd(01,01) + rrt(007) * density(05) 
  pd(01,05) = pd(01,05) + rrt(007) * density(01) 
  pd(05,01) = pd(05,01) - rrt(007) * density(05) 
  pd(05,05) = pd(05,05) - rrt(007) * density(01) 
  pd(29,01) = pd(29,01) + rrt(007) * density(05) 
  pd(29,05) = pd(29,05) + rrt(007) * density(01) 
  pd(01,01) = pd(01,01) + rrt(008) * density(05) 
  pd(01,05) = pd(01,05) + rrt(008) * density(01) 
  pd(04,01) = pd(04,01) + rrt(008) * density(05) 
  pd(04,05) = pd(04,05) + rrt(008) * density(01) 
  pd(05,01) = pd(05,01) - rrt(008) * density(05) 
  pd(05,05) = pd(05,05) - rrt(008) * density(01) 
  pd(28,01) = pd(28,01) + rrt(008) * density(05) 
  pd(28,05) = pd(28,05) + rrt(008) * density(01) 
  pd(04,01) = pd(04,01) + rrt(009) * density(05) * 2.0d0
  pd(04,05) = pd(04,05) + rrt(009) * density(01) * 2.0d0
  pd(05,01) = pd(05,01) - rrt(009) * density(05) 
  pd(05,05) = pd(05,05) - rrt(009) * density(01) 
  pd(01,01) = pd(01,01) - rrt(010) * density(05) 
  pd(01,05) = pd(01,05) - rrt(010) * density(01) 
  pd(04,01) = pd(04,01) + rrt(010) * density(05) 
  pd(04,05) = pd(04,05) + rrt(010) * density(01) 
  pd(05,01) = pd(05,01) - rrt(010) * density(05) 
  pd(05,05) = pd(05,05) - rrt(010) * density(01) 
  pd(27,01) = pd(27,01) + rrt(010) * density(05) 
  pd(27,05) = pd(27,05) + rrt(010) * density(01) 
  pd(05,01) = pd(05,01) - rrt(011) * density(05) 
  pd(05,05) = pd(05,05) - rrt(011) * density(01) 
  pd(09,01) = pd(09,01) + rrt(011) * density(05) 
  pd(09,05) = pd(09,05) + rrt(011) * density(01) 
  pd(05,01) = pd(05,01) - rrt(012) * density(05) 
  pd(05,05) = pd(05,05) - rrt(012) * density(01) 
  pd(10,01) = pd(10,01) + rrt(012) * density(05) 
  pd(10,05) = pd(10,05) + rrt(012) * density(01) 
  pd(05,01) = pd(05,01) - rrt(013) * density(05) 
  pd(05,05) = pd(05,05) - rrt(013) * density(01) 
  pd(11,01) = pd(11,01) + rrt(013) * density(05) 
  pd(11,05) = pd(11,05) + rrt(013) * density(01) 
  pd(05,01) = pd(05,01) - rrt(014) * density(05) 
  pd(05,05) = pd(05,05) - rrt(014) * density(01) 
  pd(12,01) = pd(12,01) + rrt(014) * density(05) 
  pd(12,05) = pd(12,05) + rrt(014) * density(01) 
  pd(05,01) = pd(05,01) - rrt(015) * density(05) 
  pd(05,05) = pd(05,05) - rrt(015) * density(01) 
  pd(12,01) = pd(12,01) + rrt(015) * density(05) 
  pd(12,05) = pd(12,05) + rrt(015) * density(01) 
  pd(05,01) = pd(05,01) - rrt(016) * density(05) 
  pd(05,05) = pd(05,05) - rrt(016) * density(01) 
  pd(12,01) = pd(12,01) + rrt(016) * density(05) 
  pd(12,05) = pd(12,05) + rrt(016) * density(01) 
  pd(05,01) = pd(05,01) - rrt(017) * density(05) 
  pd(05,05) = pd(05,05) - rrt(017) * density(01) 
  pd(12,01) = pd(12,01) + rrt(017) * density(05) 
  pd(12,05) = pd(12,05) + rrt(017) * density(01) 
  pd(05,01) = pd(05,01) - rrt(018) * density(05) 
  pd(05,05) = pd(05,05) - rrt(018) * density(01) 
  pd(12,01) = pd(12,01) + rrt(018) * density(05) 
  pd(12,05) = pd(12,05) + rrt(018) * density(01) 
  pd(05,01) = pd(05,01) - rrt(019) * density(05) 
  pd(05,05) = pd(05,05) - rrt(019) * density(01) 
  pd(12,01) = pd(12,01) + rrt(019) * density(05) 
  pd(12,05) = pd(12,05) + rrt(019) * density(01) 
  pd(05,01) = pd(05,01) - rrt(020) * density(05) 
  pd(05,05) = pd(05,05) - rrt(020) * density(01) 
  pd(12,01) = pd(12,01) + rrt(020) * density(05) 
  pd(12,05) = pd(12,05) + rrt(020) * density(01) 
  pd(05,01) = pd(05,01) - rrt(021) * density(05) 
  pd(05,05) = pd(05,05) - rrt(021) * density(01) 
  pd(12,01) = pd(12,01) + rrt(021) * density(05) 
  pd(12,05) = pd(12,05) + rrt(021) * density(01) 
  pd(01,01) = pd(01,01) + rrt(023) * density(03) 
  pd(01,03) = pd(01,03) + rrt(023) * density(01) 
  pd(02,01) = pd(02,01) + rrt(023) * density(03) 
  pd(02,03) = pd(02,03) + rrt(023) * density(01) 
  pd(03,01) = pd(03,01) - rrt(023) * density(03) 
  pd(03,03) = pd(03,03) - rrt(023) * density(01) 
  pd(31,01) = pd(31,01) + rrt(023) * density(03) 
  pd(31,03) = pd(31,03) + rrt(023) * density(01) 
  pd(01,01) = pd(01,01) + rrt(024) * density(03) 
  pd(01,03) = pd(01,03) + rrt(024) * density(01) 
  pd(03,01) = pd(03,01) - rrt(024) * density(03) 
  pd(03,03) = pd(03,03) - rrt(024) * density(01) 
  pd(32,01) = pd(32,01) + rrt(024) * density(03) 
  pd(32,03) = pd(32,03) + rrt(024) * density(01) 
  pd(02,01) = pd(02,01) + rrt(025) * density(03) * 2.0d0
  pd(02,03) = pd(02,03) + rrt(025) * density(01) * 2.0d0
  pd(03,01) = pd(03,01) - rrt(025) * density(03) 
  pd(03,03) = pd(03,03) - rrt(025) * density(01) 
  pd(03,01) = pd(03,01) - rrt(026) * density(03) 
  pd(03,03) = pd(03,03) - rrt(026) * density(01) 
  pd(15,01) = pd(15,01) + rrt(026) * density(03) 
  pd(15,03) = pd(15,03) + rrt(026) * density(01) 
  pd(03,01) = pd(03,01) - rrt(027) * density(03) 
  pd(03,03) = pd(03,03) - rrt(027) * density(01) 
  pd(15,01) = pd(15,01) + rrt(027) * density(03) 
  pd(15,03) = pd(15,03) + rrt(027) * density(01) 
  pd(03,01) = pd(03,01) - rrt(028) * density(03) 
  pd(03,03) = pd(03,03) - rrt(028) * density(01) 
  pd(16,01) = pd(16,01) + rrt(028) * density(03) 
  pd(16,03) = pd(16,03) + rrt(028) * density(01) 
  pd(03,01) = pd(03,01) - rrt(029) * density(03) 
  pd(03,03) = pd(03,03) - rrt(029) * density(01) 
  pd(17,01) = pd(17,01) + rrt(029) * density(03) 
  pd(17,03) = pd(17,03) + rrt(029) * density(01) 
  pd(03,01) = pd(03,01) - rrt(030) * density(03) 
  pd(03,03) = pd(03,03) - rrt(030) * density(01) 
  pd(18,01) = pd(18,01) + rrt(030) * density(03) 
  pd(18,03) = pd(18,03) + rrt(030) * density(01) 
  pd(03,01) = pd(03,01) - rrt(031) * density(03) 
  pd(03,03) = pd(03,03) - rrt(031) * density(01) 
  pd(19,01) = pd(19,01) + rrt(031) * density(03) 
  pd(19,03) = pd(19,03) + rrt(031) * density(01) 
  pd(03,01) = pd(03,01) - rrt(032) * density(03) 
  pd(03,03) = pd(03,03) - rrt(032) * density(01) 
  pd(20,01) = pd(20,01) + rrt(032) * density(03) 
  pd(20,03) = pd(20,03) + rrt(032) * density(01) 
  pd(03,01) = pd(03,01) - rrt(033) * density(03) 
  pd(03,03) = pd(03,03) - rrt(033) * density(01) 
  pd(21,01) = pd(21,01) + rrt(033) * density(03) 
  pd(21,03) = pd(21,03) + rrt(033) * density(01) 
  pd(03,01) = pd(03,01) - rrt(034) * density(03) 
  pd(03,03) = pd(03,03) - rrt(034) * density(01) 
  pd(22,01) = pd(22,01) + rrt(034) * density(03) 
  pd(22,03) = pd(22,03) + rrt(034) * density(01) 
  pd(03,01) = pd(03,01) - rrt(035) * density(03) 
  pd(03,03) = pd(03,03) - rrt(035) * density(01) 
  pd(25,01) = pd(25,01) + rrt(035) * density(03) 
  pd(25,03) = pd(25,03) + rrt(035) * density(01) 
  pd(03,01) = pd(03,01) - rrt(036) * density(03) 
  pd(03,03) = pd(03,03) - rrt(036) * density(01) 
  pd(25,01) = pd(25,01) + rrt(036) * density(03) 
  pd(25,03) = pd(25,03) + rrt(036) * density(01) 
  pd(03,01) = pd(03,01) - rrt(037) * density(03) 
  pd(03,03) = pd(03,03) - rrt(037) * density(01) 
  pd(25,01) = pd(25,01) + rrt(037) * density(03) 
  pd(25,03) = pd(25,03) + rrt(037) * density(01) 
  pd(03,01) = pd(03,01) - rrt(038) * density(03) 
  pd(03,03) = pd(03,03) - rrt(038) * density(01) 
  pd(24,01) = pd(24,01) + rrt(038) * density(03) 
  pd(24,03) = pd(24,03) + rrt(038) * density(01) 
  pd(03,01) = pd(03,01) - rrt(039) * density(03) 
  pd(03,03) = pd(03,03) - rrt(039) * density(01) 
  pd(24,01) = pd(24,01) + rrt(039) * density(03) 
  pd(24,03) = pd(24,03) + rrt(039) * density(01) 
  pd(03,01) = pd(03,01) - rrt(040) * density(03) 
  pd(03,03) = pd(03,03) - rrt(040) * density(01) 
  pd(24,01) = pd(24,01) + rrt(040) * density(03) 
  pd(24,03) = pd(24,03) + rrt(040) * density(01) 
  pd(03,01) = pd(03,01) - rrt(041) * density(03) 
  pd(03,03) = pd(03,03) - rrt(041) * density(01) 
  pd(23,01) = pd(23,01) + rrt(041) * density(03) 
  pd(23,03) = pd(23,03) + rrt(041) * density(01) 
  pd(03,01) = pd(03,01) - rrt(042) * density(03) 
  pd(03,03) = pd(03,03) - rrt(042) * density(01) 
  pd(23,01) = pd(23,01) + rrt(042) * density(03) 
  pd(23,03) = pd(23,03) + rrt(042) * density(01) 
  pd(03,01) = pd(03,01) - rrt(043) * density(03) 
  pd(03,03) = pd(03,03) - rrt(043) * density(01) 
  pd(23,01) = pd(23,01) + rrt(043) * density(03) 
  pd(23,03) = pd(23,03) + rrt(043) * density(01) 
  pd(03,01) = pd(03,01) - rrt(044) * density(03) 
  pd(03,03) = pd(03,03) - rrt(044) * density(01) 
  pd(26,01) = pd(26,01) + rrt(044) * density(03) 
  pd(26,03) = pd(26,03) + rrt(044) * density(01) 
  pd(03,01) = pd(03,01) - rrt(045) * density(03) 
  pd(03,03) = pd(03,03) - rrt(045) * density(01) 
  pd(26,01) = pd(26,01) + rrt(045) * density(03) 
  pd(26,03) = pd(26,03) + rrt(045) * density(01) 
  pd(03,01) = pd(03,01) - rrt(046) * density(03) 
  pd(03,03) = pd(03,03) - rrt(046) * density(01) 
  pd(26,01) = pd(26,01) + rrt(046) * density(03) 
  pd(26,03) = pd(26,03) + rrt(046) * density(01) 
  pd(02,01) = pd(02,01) + rrt(047) * density(06) 
  pd(02,06) = pd(02,06) + rrt(047) * density(01) 
  pd(04,01) = pd(04,01) + rrt(047) * density(06) 
  pd(04,06) = pd(04,06) + rrt(047) * density(01) 
  pd(06,01) = pd(06,01) - rrt(047) * density(06) 
  pd(06,06) = pd(06,06) - rrt(047) * density(01) 
  pd(01,01) = pd(01,01) + rrt(048) * density(06) 
  pd(01,06) = pd(01,06) + rrt(048) * density(01) 
  pd(06,01) = pd(06,01) - rrt(048) * density(06) 
  pd(06,06) = pd(06,06) - rrt(048) * density(01) 
  pd(35,01) = pd(35,01) + rrt(048) * density(06) 
  pd(35,06) = pd(35,06) + rrt(048) * density(01) 
  pd(01,01) = pd(01,01) + rrt(049) * density(06) 
  pd(01,06) = pd(01,06) + rrt(049) * density(01) 
  pd(04,01) = pd(04,01) + rrt(049) * density(06) 
  pd(04,06) = pd(04,06) + rrt(049) * density(01) 
  pd(06,01) = pd(06,01) - rrt(049) * density(06) 
  pd(06,06) = pd(06,06) - rrt(049) * density(01) 
  pd(31,01) = pd(31,01) + rrt(049) * density(06) 
  pd(31,06) = pd(31,06) + rrt(049) * density(01) 
  pd(01,01) = pd(01,01) + rrt(050) * density(07) 
  pd(01,07) = pd(01,07) + rrt(050) * density(01) 
  pd(07,01) = pd(07,01) - rrt(050) * density(07) 
  pd(07,07) = pd(07,07) - rrt(050) * density(01) 
  pd(36,01) = pd(36,01) + rrt(050) * density(07) 
  pd(36,07) = pd(36,07) + rrt(050) * density(01) 
  pd(01,01) = pd(01,01) + rrt(051) * density(07) 
  pd(01,07) = pd(01,07) + rrt(051) * density(01) 
  pd(04,01) = pd(04,01) + rrt(051) * density(07) 
  pd(04,07) = pd(04,07) + rrt(051) * density(01) 
  pd(07,01) = pd(07,01) - rrt(051) * density(07) 
  pd(07,07) = pd(07,07) - rrt(051) * density(01) 
  pd(35,01) = pd(35,01) + rrt(051) * density(07) 
  pd(35,07) = pd(35,07) + rrt(051) * density(01) 
  pd(02,01) = pd(02,01) + rrt(052) * density(07) 
  pd(02,07) = pd(02,07) + rrt(052) * density(01) 
  pd(05,01) = pd(05,01) + rrt(052) * density(07) 
  pd(05,07) = pd(05,07) + rrt(052) * density(01) 
  pd(07,01) = pd(07,01) - rrt(052) * density(07) 
  pd(07,07) = pd(07,07) - rrt(052) * density(01) 
  pd(04,01) = pd(04,01) + rrt(053) * density(07) 
  pd(04,07) = pd(04,07) + rrt(053) * density(01) 
  pd(06,01) = pd(06,01) + rrt(053) * density(07) 
  pd(06,07) = pd(06,07) + rrt(053) * density(01) 
  pd(07,01) = pd(07,01) - rrt(053) * density(07) 
  pd(07,07) = pd(07,07) - rrt(053) * density(01) 
  pd(01,01) = pd(01,01) + rrt(055) * density(08) 
  pd(01,08) = pd(01,08) + rrt(055) * density(01) 
  pd(08,01) = pd(08,01) - rrt(055) * density(08) 
  pd(08,08) = pd(08,08) - rrt(055) * density(01) 
  pd(37,01) = pd(37,01) + rrt(055) * density(08) 
  pd(37,08) = pd(37,08) + rrt(055) * density(01) 
  pd(01,01) = pd(01,01) + rrt(056) * density(08) 
  pd(01,08) = pd(01,08) + rrt(056) * density(01) 
  pd(04,01) = pd(04,01) + rrt(056) * density(08) 
  pd(04,08) = pd(04,08) + rrt(056) * density(01) 
  pd(08,01) = pd(08,01) - rrt(056) * density(08) 
  pd(08,08) = pd(08,08) - rrt(056) * density(01) 
  pd(36,01) = pd(36,01) + rrt(056) * density(08) 
  pd(36,08) = pd(36,08) + rrt(056) * density(01) 
  pd(04,01) = pd(04,01) + rrt(057) * density(08) 
  pd(04,08) = pd(04,08) + rrt(057) * density(01) 
  pd(07,01) = pd(07,01) + rrt(057) * density(08) 
  pd(07,08) = pd(07,08) + rrt(057) * density(01) 
  pd(08,01) = pd(08,01) - rrt(057) * density(08) 
  pd(08,08) = pd(08,08) - rrt(057) * density(01) 
  pd(05,01) = pd(05,01) + rrt(058) * density(08) 
  pd(05,08) = pd(05,08) + rrt(058) * density(01) 
  pd(06,01) = pd(06,01) + rrt(058) * density(08) 
  pd(06,08) = pd(06,08) + rrt(058) * density(01) 
  pd(08,01) = pd(08,01) - rrt(058) * density(08) 
  pd(08,08) = pd(08,08) - rrt(058) * density(01) 
  pd(01,01) = pd(01,01) + rrt(059) * density(08) 
  pd(01,08) = pd(01,08) + rrt(059) * density(01) 
  pd(05,01) = pd(05,01) + rrt(059) * density(08) 
  pd(05,08) = pd(05,08) + rrt(059) * density(01) 
  pd(08,01) = pd(08,01) - rrt(059) * density(08) 
  pd(08,08) = pd(08,08) - rrt(059) * density(01) 
  pd(35,01) = pd(35,01) + rrt(059) * density(08) 
  pd(35,08) = pd(35,08) + rrt(059) * density(01) 
  pd(01,01) = pd(01,01) + rrt(060) * density(08) 
  pd(01,08) = pd(01,08) + rrt(060) * density(01) 
  pd(04,01) = pd(04,01) + rrt(060) * density(08) 
  pd(04,08) = pd(04,08) + rrt(060) * density(01) 
  pd(05,01) = pd(05,01) + rrt(060) * density(08) 
  pd(05,08) = pd(05,08) + rrt(060) * density(01) 
  pd(08,01) = pd(08,01) - rrt(060) * density(08) 
  pd(08,08) = pd(08,08) - rrt(060) * density(01) 
  pd(31,01) = pd(31,01) + rrt(060) * density(08) 
  pd(31,08) = pd(31,08) + rrt(060) * density(01) 
  pd(01,01) = pd(01,01) + rrt(061) * density(08) 
  pd(01,08) = pd(01,08) + rrt(061) * density(01) 
  pd(07,01) = pd(07,01) + rrt(061) * density(08) 
  pd(07,08) = pd(07,08) + rrt(061) * density(01) 
  pd(08,01) = pd(08,01) - rrt(061) * density(08) 
  pd(08,08) = pd(08,08) - rrt(061) * density(01) 
  pd(28,01) = pd(28,01) + rrt(061) * density(08) 
  pd(28,08) = pd(28,08) + rrt(061) * density(01) 
  pd(01,01) = pd(01,01) + rrt(062) * density(08) 
  pd(01,08) = pd(01,08) + rrt(062) * density(01) 
  pd(06,01) = pd(06,01) + rrt(062) * density(08) 
  pd(06,08) = pd(06,08) + rrt(062) * density(01) 
  pd(08,01) = pd(08,01) - rrt(062) * density(08) 
  pd(08,08) = pd(08,08) - rrt(062) * density(01) 
  pd(29,01) = pd(29,01) + rrt(062) * density(08) 
  pd(29,08) = pd(29,08) + rrt(062) * density(01) 
  pd(01,01) = pd(01,01) - rrt(063) * density(32) 
  pd(01,32) = pd(01,32) - rrt(063) * density(01) 
  pd(02,01) = pd(02,01) + rrt(063) * density(32) * 2.0d0
  pd(02,32) = pd(02,32) + rrt(063) * density(01) * 2.0d0
  pd(32,01) = pd(32,01) - rrt(063) * density(32) 
  pd(32,32) = pd(32,32) - rrt(063) * density(01) 
  pd(01,01) = pd(01,01) - rrt(064) * density(32) 
  pd(01,32) = pd(01,32) - rrt(064) * density(01) 
  pd(02,01) = pd(02,01) + rrt(064) * density(32) 
  pd(02,32) = pd(02,32) + rrt(064) * density(01) 
  pd(13,01) = pd(13,01) + rrt(064) * density(32) 
  pd(13,32) = pd(13,32) + rrt(064) * density(01) 
  pd(32,01) = pd(32,01) - rrt(064) * density(32) 
  pd(32,32) = pd(32,32) - rrt(064) * density(01) 
  pd(01,01) = pd(01,01) - rrt(065) * density(32) 
  pd(01,32) = pd(01,32) - rrt(065) * density(01) 
  pd(02,01) = pd(02,01) + rrt(065) * density(32) 
  pd(02,32) = pd(02,32) + rrt(065) * density(01) 
  pd(14,01) = pd(14,01) + rrt(065) * density(32) 
  pd(14,32) = pd(14,32) + rrt(065) * density(01) 
  pd(32,01) = pd(32,01) - rrt(065) * density(32) 
  pd(32,32) = pd(32,32) - rrt(065) * density(01) 
  pd(01,01) = pd(01,01) - rrt(066) * density(33) 
  pd(01,33) = pd(01,33) - rrt(066) * density(01) 
  pd(02,01) = pd(02,01) + rrt(066) * density(33) 
  pd(02,33) = pd(02,33) + rrt(066) * density(01) 
  pd(03,01) = pd(03,01) + rrt(066) * density(33) 
  pd(03,33) = pd(03,33) + rrt(066) * density(01) 
  pd(33,01) = pd(33,01) - rrt(066) * density(33) 
  pd(33,33) = pd(33,33) - rrt(066) * density(01) 
  pd(01,01) = pd(01,01) - rrt(067) * density(33) 
  pd(01,33) = pd(01,33) - rrt(067) * density(01) 
  pd(02,01) = pd(02,01) + rrt(067) * density(33) 
  pd(02,33) = pd(02,33) + rrt(067) * density(01) 
  pd(25,01) = pd(25,01) + rrt(067) * density(33) 
  pd(25,33) = pd(25,33) + rrt(067) * density(01) 
  pd(33,01) = pd(33,01) - rrt(067) * density(33) 
  pd(33,33) = pd(33,33) - rrt(067) * density(01) 
  pd(01,01) = pd(01,01) - rrt(068) * density(33) 
  pd(01,33) = pd(01,33) - rrt(068) * density(01) 
  pd(02,01) = pd(02,01) + rrt(068) * density(33) 
  pd(02,33) = pd(02,33) + rrt(068) * density(01) 
  pd(24,01) = pd(24,01) + rrt(068) * density(33) 
  pd(24,33) = pd(24,33) + rrt(068) * density(01) 
  pd(33,01) = pd(33,01) - rrt(068) * density(33) 
  pd(33,33) = pd(33,33) - rrt(068) * density(01) 
  pd(01,01) = pd(01,01) - rrt(069) * density(34) 
  pd(01,34) = pd(01,34) - rrt(069) * density(01) 
  pd(03,01) = pd(03,01) + rrt(069) * density(34) * 2.0d0
  pd(03,34) = pd(03,34) + rrt(069) * density(01) * 2.0d0
  pd(34,01) = pd(34,01) - rrt(069) * density(34) 
  pd(34,34) = pd(34,34) - rrt(069) * density(01) 
  pd(01,01) = pd(01,01) - rrt(070) * density(34) 
  pd(01,34) = pd(01,34) - rrt(070) * density(01) 
  pd(02,01) = pd(02,01) + rrt(070) * density(34) * 2.0d0
  pd(02,34) = pd(02,34) + rrt(070) * density(01) * 2.0d0
  pd(03,01) = pd(03,01) + rrt(070) * density(34) 
  pd(03,34) = pd(03,34) + rrt(070) * density(01) 
  pd(34,01) = pd(34,01) - rrt(070) * density(34) 
  pd(34,34) = pd(34,34) - rrt(070) * density(01) 
  pd(01,01) = pd(01,01) - rrt(071) * density(29) 
  pd(01,29) = pd(01,29) - rrt(071) * density(01) 
  pd(04,01) = pd(04,01) + rrt(071) * density(29) * 2.0d0
  pd(04,29) = pd(04,29) + rrt(071) * density(01) * 2.0d0
  pd(29,01) = pd(29,01) - rrt(071) * density(29) 
  pd(29,29) = pd(29,29) - rrt(071) * density(01) 
  pd(01,01) = pd(01,01) - rrt(072) * density(30) 
  pd(01,30) = pd(01,30) - rrt(072) * density(01) 
  pd(04,01) = pd(04,01) + rrt(072) * density(30) 
  pd(04,30) = pd(04,30) + rrt(072) * density(01) 
  pd(05,01) = pd(05,01) + rrt(072) * density(30) 
  pd(05,30) = pd(05,30) + rrt(072) * density(01) 
  pd(30,01) = pd(30,01) - rrt(072) * density(30) 
  pd(30,30) = pd(30,30) - rrt(072) * density(01) 
  pd(01,01) = pd(01,01) - rrt(073) * density(30) 
  pd(01,30) = pd(01,30) - rrt(073) * density(01) 
  pd(04,01) = pd(04,01) + rrt(073) * density(30) * 3.0d0
  pd(04,30) = pd(04,30) + rrt(073) * density(01) * 3.0d0
  pd(30,01) = pd(30,01) - rrt(073) * density(30) 
  pd(30,30) = pd(30,30) - rrt(073) * density(01) 
  pd(01,01) = pd(01,01) - rrt(074) * density(35) 
  pd(01,35) = pd(01,35) - rrt(074) * density(01) 
  pd(02,01) = pd(02,01) + rrt(074) * density(35) 
  pd(02,35) = pd(02,35) + rrt(074) * density(01) 
  pd(04,01) = pd(04,01) + rrt(074) * density(35) 
  pd(04,35) = pd(04,35) + rrt(074) * density(01) 
  pd(35,01) = pd(35,01) - rrt(074) * density(35) 
  pd(35,35) = pd(35,35) - rrt(074) * density(01) 
  pd(01,01) = pd(01,01) - rrt(075) * density(36) 
  pd(01,36) = pd(01,36) - rrt(075) * density(01) 
  pd(04,01) = pd(04,01) + rrt(075) * density(36) 
  pd(04,36) = pd(04,36) + rrt(075) * density(01) 
  pd(06,01) = pd(06,01) + rrt(075) * density(36) 
  pd(06,36) = pd(06,36) + rrt(075) * density(01) 
  pd(36,01) = pd(36,01) - rrt(075) * density(36) 
  pd(36,36) = pd(36,36) - rrt(075) * density(01) 
  pd(01,01) = pd(01,01) - rrt(076) * density(36) 
  pd(01,36) = pd(01,36) - rrt(076) * density(01) 
  pd(02,01) = pd(02,01) + rrt(076) * density(36) 
  pd(02,36) = pd(02,36) + rrt(076) * density(01) 
  pd(04,01) = pd(04,01) + rrt(076) * density(36) * 2.0d0
  pd(04,36) = pd(04,36) + rrt(076) * density(01) * 2.0d0
  pd(36,01) = pd(36,01) - rrt(076) * density(36) 
  pd(36,36) = pd(36,36) - rrt(076) * density(01) 
  pd(01,01) = pd(01,01) - rrt(077) * density(37) 
  pd(01,37) = pd(01,37) - rrt(077) * density(01) 
  pd(04,01) = pd(04,01) + rrt(077) * density(37) * 2.0d0
  pd(04,37) = pd(04,37) + rrt(077) * density(01) * 2.0d0
  pd(06,01) = pd(06,01) + rrt(077) * density(37) 
  pd(06,37) = pd(06,37) + rrt(077) * density(01) 
  pd(37,01) = pd(37,01) - rrt(077) * density(37) 
  pd(37,37) = pd(37,37) - rrt(077) * density(01) 
  pd(01,01) = pd(01,01) - rrt(078) * density(37) 
  pd(01,37) = pd(01,37) - rrt(078) * density(01) 
  pd(04,01) = pd(04,01) + rrt(078) * density(37) 
  pd(04,37) = pd(04,37) + rrt(078) * density(01) 
  pd(07,01) = pd(07,01) + rrt(078) * density(37) 
  pd(07,37) = pd(07,37) + rrt(078) * density(01) 
  pd(37,01) = pd(37,01) - rrt(078) * density(37) 
  pd(37,37) = pd(37,37) - rrt(078) * density(01) 
  pd(01,01) = pd(01,01) - rrt(079) * density(38) 
  pd(01,38) = pd(01,38) - rrt(079) * density(01) 
  pd(04,01) = pd(04,01) + rrt(079) * density(38) * 2.0d0
  pd(04,38) = pd(04,38) + rrt(079) * density(01) * 2.0d0
  pd(07,01) = pd(07,01) + rrt(079) * density(38) 
  pd(07,38) = pd(07,38) + rrt(079) * density(01) 
  pd(38,01) = pd(38,01) - rrt(079) * density(38) 
  pd(38,38) = pd(38,38) - rrt(079) * density(01) 
  pd(01,01) = pd(01,01) - rrt(080) * density(38) 
  pd(01,38) = pd(01,38) - rrt(080) * density(01) 
  pd(04,01) = pd(04,01) + rrt(080) * density(38) 
  pd(04,38) = pd(04,38) + rrt(080) * density(01) 
  pd(08,01) = pd(08,01) + rrt(080) * density(38) 
  pd(08,38) = pd(08,38) + rrt(080) * density(01) 
  pd(38,01) = pd(38,01) - rrt(080) * density(38) 
  pd(38,38) = pd(38,38) - rrt(080) * density(01) 
  pd(01,01) = pd(01,01) - rrt(081) * density(38) 
  pd(01,38) = pd(01,38) - rrt(081) * density(01) 
  pd(05,01) = pd(05,01) + rrt(081) * density(38) 
  pd(05,38) = pd(05,38) + rrt(081) * density(01) 
  pd(07,01) = pd(07,01) + rrt(081) * density(38) 
  pd(07,38) = pd(07,38) + rrt(081) * density(01) 
  pd(38,01) = pd(38,01) - rrt(081) * density(38) 
  pd(38,38) = pd(38,38) - rrt(081) * density(01) 
  pd(01,01) = pd(01,01) - rrt(082) * density(39) 
  pd(01,39) = pd(01,39) - rrt(082) * density(01) 
  pd(03,01) = pd(03,01) + rrt(082) * density(39) 
  pd(03,39) = pd(03,39) + rrt(082) * density(01) 
  pd(04,01) = pd(04,01) + rrt(082) * density(39) 
  pd(04,39) = pd(04,39) + rrt(082) * density(01) 
  pd(39,01) = pd(39,01) - rrt(082) * density(39) 
  pd(39,39) = pd(39,39) - rrt(082) * density(01) 
  pd(01,01) = pd(01,01) - rrt(083) * density(01) * density(31) * 2.0d0
  pd(01,31) = pd(01,31) - rrt(083) * density(01)**2 
  pd(02,01) = pd(02,01) + rrt(083) * density(01) * density(31) * 2.0d0
  pd(02,31) = pd(02,31) + rrt(083) * density(01)**2 
  pd(31,01) = pd(31,01) - rrt(083) * density(01) * density(31) * 2.0d0
  pd(31,31) = pd(31,31) - rrt(083) * density(01)**2 
  pd(01,01) = pd(01,01) - rrt(084) * density(31) 
  pd(01,31) = pd(01,31) - rrt(084) * density(01) 
  pd(02,01) = pd(02,01) + rrt(084) * density(31) 
  pd(02,31) = pd(02,31) + rrt(084) * density(01) 
  pd(31,01) = pd(31,01) - rrt(084) * density(31) 
  pd(31,31) = pd(31,31) - rrt(084) * density(01) 
  pd(01,01) = pd(01,01) - rrt(085) * density(01) * density(32) * 2.0d0
  pd(01,32) = pd(01,32) - rrt(085) * density(01)**2 
  pd(03,01) = pd(03,01) + rrt(085) * density(01) * density(32) * 2.0d0
  pd(03,32) = pd(03,32) + rrt(085) * density(01)**2 
  pd(32,01) = pd(32,01) - rrt(085) * density(01) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(085) * density(01)**2 
  pd(01,01) = pd(01,01) - rrt(086) * density(32) 
  pd(01,32) = pd(01,32) - rrt(086) * density(01) 
  pd(03,01) = pd(03,01) + rrt(086) * density(32) 
  pd(03,32) = pd(03,32) + rrt(086) * density(01) 
  pd(32,01) = pd(32,01) - rrt(086) * density(32) 
  pd(32,32) = pd(32,32) - rrt(086) * density(01) 
  pd(06,08) = pd(06,08) + rrt(087) * density(31) 
  pd(06,31) = pd(06,31) + rrt(087) * density(08) 
  pd(08,08) = pd(08,08) - rrt(087) * density(31) 
  pd(08,31) = pd(08,31) - rrt(087) * density(08) 
  pd(31,08) = pd(31,08) - rrt(087) * density(31) 
  pd(31,31) = pd(31,31) - rrt(087) * density(08) 
  pd(36,08) = pd(36,08) + rrt(087) * density(31) 
  pd(36,31) = pd(36,31) + rrt(087) * density(08) 
  pd(02,08) = pd(02,08) + rrt(088) * density(31) 
  pd(02,31) = pd(02,31) + rrt(088) * density(08) 
  pd(08,08) = pd(08,08) - rrt(088) * density(31) 
  pd(08,31) = pd(08,31) - rrt(088) * density(08) 
  pd(31,08) = pd(31,08) - rrt(088) * density(31) 
  pd(31,31) = pd(31,31) - rrt(088) * density(08) 
  pd(37,08) = pd(37,08) + rrt(088) * density(31) 
  pd(37,31) = pd(37,31) + rrt(088) * density(08) 
  pd(05,08) = pd(05,08) + rrt(089) * density(31) 
  pd(05,31) = pd(05,31) + rrt(089) * density(08) 
  pd(08,08) = pd(08,08) - rrt(089) * density(31) 
  pd(08,31) = pd(08,31) - rrt(089) * density(08) 
  pd(31,08) = pd(31,08) - rrt(089) * density(31) 
  pd(31,31) = pd(31,31) - rrt(089) * density(08) 
  pd(39,08) = pd(39,08) + rrt(089) * density(31) 
  pd(39,31) = pd(39,31) + rrt(089) * density(08) 
  pd(04,05) = pd(04,05) + rrt(090) * density(31) 
  pd(04,31) = pd(04,31) + rrt(090) * density(05) 
  pd(05,05) = pd(05,05) - rrt(090) * density(31) 
  pd(05,31) = pd(05,31) - rrt(090) * density(05) 
  pd(31,05) = pd(31,05) - rrt(090) * density(31) 
  pd(31,31) = pd(31,31) - rrt(090) * density(05) 
  pd(35,05) = pd(35,05) + rrt(090) * density(31) 
  pd(35,31) = pd(35,31) + rrt(090) * density(05) 
  pd(02,02) = pd(02,02) - rrt(091) * density(32) 
  pd(02,32) = pd(02,32) - rrt(091) * density(02) 
  pd(03,02) = pd(03,02) + rrt(091) * density(32) 
  pd(03,32) = pd(03,32) + rrt(091) * density(02) 
  pd(31,02) = pd(31,02) + rrt(091) * density(32) 
  pd(31,32) = pd(31,32) + rrt(091) * density(02) 
  pd(32,02) = pd(32,02) - rrt(091) * density(32) 
  pd(32,32) = pd(32,32) - rrt(091) * density(02) 
  pd(02,25) = pd(02,25) + rrt(092) * density(32) 
  pd(02,32) = pd(02,32) + rrt(092) * density(25) 
  pd(25,25) = pd(25,25) - rrt(092) * density(32) 
  pd(25,32) = pd(25,32) - rrt(092) * density(25) 
  pd(32,25) = pd(32,25) - rrt(092) * density(32) 
  pd(32,32) = pd(32,32) - rrt(092) * density(25) 
  pd(33,25) = pd(33,25) + rrt(092) * density(32) 
  pd(33,32) = pd(33,32) + rrt(092) * density(25) 
  pd(04,05) = pd(04,05) + rrt(093) * density(32) 
  pd(04,32) = pd(04,32) + rrt(093) * density(05) 
  pd(05,05) = pd(05,05) - rrt(093) * density(32) 
  pd(05,32) = pd(05,32) - rrt(093) * density(05) 
  pd(32,05) = pd(32,05) - rrt(093) * density(32) 
  pd(32,32) = pd(32,32) - rrt(093) * density(05) 
  pd(39,05) = pd(39,05) + rrt(093) * density(32) 
  pd(39,32) = pd(39,32) + rrt(093) * density(05) 
  pd(03,08) = pd(03,08) + rrt(094) * density(32) 
  pd(03,32) = pd(03,32) + rrt(094) * density(08) 
  pd(08,08) = pd(08,08) - rrt(094) * density(32) 
  pd(08,32) = pd(08,32) - rrt(094) * density(08) 
  pd(32,08) = pd(32,08) - rrt(094) * density(32) 
  pd(32,32) = pd(32,32) - rrt(094) * density(08) 
  pd(37,08) = pd(37,08) + rrt(094) * density(32) 
  pd(37,32) = pd(37,32) + rrt(094) * density(08) 
  pd(02,02) = pd(02,02) - rrt(095) * density(33) 
  pd(02,33) = pd(02,33) - rrt(095) * density(02) 
  pd(03,02) = pd(03,02) + rrt(095) * density(33) 
  pd(03,33) = pd(03,33) + rrt(095) * density(02) 
  pd(32,02) = pd(32,02) + rrt(095) * density(33) 
  pd(32,33) = pd(32,33) + rrt(095) * density(02) 
  pd(33,02) = pd(33,02) - rrt(095) * density(33) 
  pd(33,33) = pd(33,33) - rrt(095) * density(02) 
  pd(02,02) = pd(02,02) - rrt(096) * density(34) 
  pd(02,34) = pd(02,34) - rrt(096) * density(02) 
  pd(03,02) = pd(03,02) + rrt(096) * density(34) * 2.0d0
  pd(03,34) = pd(03,34) + rrt(096) * density(02) * 2.0d0
  pd(31,02) = pd(31,02) + rrt(096) * density(34) 
  pd(31,34) = pd(31,34) + rrt(096) * density(02) 
  pd(34,02) = pd(34,02) - rrt(096) * density(34) 
  pd(34,34) = pd(34,34) - rrt(096) * density(02) 
  pd(03,03) = pd(03,03) + rrt(097) * density(34) 
  pd(03,34) = pd(03,34) + rrt(097) * density(03) 
  pd(32,03) = pd(32,03) + rrt(097) * density(34) 
  pd(32,34) = pd(32,34) + rrt(097) * density(03) 
  pd(34,03) = pd(34,03) - rrt(097) * density(34) 
  pd(34,34) = pd(34,34) - rrt(097) * density(03) 
  pd(04,08) = pd(04,08) + rrt(098) * density(28) 
  pd(04,28) = pd(04,28) + rrt(098) * density(08) 
  pd(08,08) = pd(08,08) - rrt(098) * density(28) 
  pd(08,28) = pd(08,28) - rrt(098) * density(08) 
  pd(28,08) = pd(28,08) - rrt(098) * density(28) 
  pd(28,28) = pd(28,28) - rrt(098) * density(08) 
  pd(37,08) = pd(37,08) + rrt(098) * density(28) 
  pd(37,28) = pd(37,28) + rrt(098) * density(08) 
  pd(04,06) = pd(04,06) + rrt(099) * density(28) 
  pd(04,28) = pd(04,28) + rrt(099) * density(06) 
  pd(06,06) = pd(06,06) - rrt(099) * density(28) 
  pd(06,28) = pd(06,28) - rrt(099) * density(06) 
  pd(28,06) = pd(28,06) - rrt(099) * density(28) 
  pd(28,28) = pd(28,28) - rrt(099) * density(06) 
  pd(35,06) = pd(35,06) + rrt(099) * density(28) 
  pd(35,28) = pd(35,28) + rrt(099) * density(06) 
  pd(04,07) = pd(04,07) + rrt(100) * density(28) 
  pd(04,28) = pd(04,28) + rrt(100) * density(07) 
  pd(07,07) = pd(07,07) - rrt(100) * density(28) 
  pd(07,28) = pd(07,28) - rrt(100) * density(07) 
  pd(28,07) = pd(28,07) - rrt(100) * density(28) 
  pd(28,28) = pd(28,28) - rrt(100) * density(07) 
  pd(36,07) = pd(36,07) + rrt(100) * density(28) 
  pd(36,28) = pd(36,28) + rrt(100) * density(07) 
  pd(04,04) = pd(04,04) - rrt(101) * density(28) 
  pd(04,28) = pd(04,28) - rrt(101) * density(04) 
  pd(28,04) = pd(28,04) - rrt(101) * density(28) 
  pd(28,28) = pd(28,28) - rrt(101) * density(04) 
  pd(29,04) = pd(29,04) + rrt(101) * density(28) 
  pd(29,28) = pd(29,28) + rrt(101) * density(04) 
  pd(04,05) = pd(04,05) + rrt(102) * density(28) 
  pd(04,28) = pd(04,28) + rrt(102) * density(05) 
  pd(05,05) = pd(05,05) - rrt(102) * density(28) 
  pd(05,28) = pd(05,28) - rrt(102) * density(05) 
  pd(28,05) = pd(28,05) - rrt(102) * density(28) 
  pd(28,28) = pd(28,28) - rrt(102) * density(05) 
  pd(29,05) = pd(29,05) + rrt(102) * density(28) 
  pd(29,28) = pd(29,28) + rrt(102) * density(05) 
  pd(04,04) = pd(04,04) - rrt(103) * density(29) 
  pd(04,29) = pd(04,29) - rrt(103) * density(04) 
  pd(05,04) = pd(05,04) + rrt(103) * density(29) 
  pd(05,29) = pd(05,29) + rrt(103) * density(04) 
  pd(28,04) = pd(28,04) + rrt(103) * density(29) 
  pd(28,29) = pd(28,29) + rrt(103) * density(04) 
  pd(29,04) = pd(29,04) - rrt(103) * density(29) 
  pd(29,29) = pd(29,29) - rrt(103) * density(04) 
  pd(04,05) = pd(04,05) + rrt(104) * density(29) 
  pd(04,29) = pd(04,29) + rrt(104) * density(05) 
  pd(05,05) = pd(05,05) - rrt(104) * density(29) 
  pd(05,29) = pd(05,29) - rrt(104) * density(05) 
  pd(29,05) = pd(29,05) - rrt(104) * density(29) 
  pd(29,29) = pd(29,29) - rrt(104) * density(05) 
  pd(30,05) = pd(30,05) + rrt(104) * density(29) 
  pd(30,29) = pd(30,29) + rrt(104) * density(05) 
  pd(05,08) = pd(05,08) + rrt(105) * density(29) 
  pd(05,29) = pd(05,29) + rrt(105) * density(08) 
  pd(08,08) = pd(08,08) - rrt(105) * density(29) 
  pd(08,29) = pd(08,29) - rrt(105) * density(08) 
  pd(29,08) = pd(29,08) - rrt(105) * density(29) 
  pd(29,29) = pd(29,29) - rrt(105) * density(08) 
  pd(37,08) = pd(37,08) + rrt(105) * density(29) 
  pd(37,29) = pd(37,29) + rrt(105) * density(08) 
  pd(03,03) = pd(03,03) - rrt(106) * density(29) 
  pd(03,29) = pd(03,29) - rrt(106) * density(03) 
  pd(04,03) = pd(04,03) + rrt(106) * density(29) 
  pd(04,29) = pd(04,29) + rrt(106) * density(03) 
  pd(29,03) = pd(29,03) - rrt(106) * density(29) 
  pd(29,29) = pd(29,29) - rrt(106) * density(03) 
  pd(39,03) = pd(39,03) + rrt(106) * density(29) 
  pd(39,29) = pd(39,29) + rrt(106) * density(03) 
  pd(04,05) = pd(04,05) + rrt(107) * density(35) 
  pd(04,35) = pd(04,35) + rrt(107) * density(05) 
  pd(05,05) = pd(05,05) - rrt(107) * density(35) 
  pd(05,35) = pd(05,35) - rrt(107) * density(05) 
  pd(35,05) = pd(35,05) - rrt(107) * density(35) 
  pd(35,35) = pd(35,35) - rrt(107) * density(05) 
  pd(36,05) = pd(36,05) + rrt(107) * density(35) 
  pd(36,35) = pd(36,35) + rrt(107) * density(05) 
  pd(02,05) = pd(02,05) + rrt(108) * density(35) 
  pd(02,35) = pd(02,35) + rrt(108) * density(05) 
  pd(05,05) = pd(05,05) - rrt(108) * density(35) 
  pd(05,35) = pd(05,35) - rrt(108) * density(05) 
  pd(30,05) = pd(30,05) + rrt(108) * density(35) 
  pd(30,35) = pd(30,35) + rrt(108) * density(05) 
  pd(35,05) = pd(35,05) - rrt(108) * density(35) 
  pd(35,35) = pd(35,35) - rrt(108) * density(05) 
  pd(06,08) = pd(06,08) + rrt(109) * density(35) 
  pd(06,35) = pd(06,35) + rrt(109) * density(08) 
  pd(08,08) = pd(08,08) - rrt(109) * density(35) 
  pd(08,35) = pd(08,35) - rrt(109) * density(08) 
  pd(35,08) = pd(35,08) - rrt(109) * density(35) 
  pd(35,35) = pd(35,35) - rrt(109) * density(08) 
  pd(37,08) = pd(37,08) + rrt(109) * density(35) 
  pd(37,35) = pd(37,35) + rrt(109) * density(08) 
  pd(02,08) = pd(02,08) + rrt(110) * density(35) 
  pd(02,35) = pd(02,35) + rrt(110) * density(08) 
  pd(08,08) = pd(08,08) - rrt(110) * density(35) 
  pd(08,35) = pd(08,35) - rrt(110) * density(08) 
  pd(35,08) = pd(35,08) - rrt(110) * density(35) 
  pd(35,35) = pd(35,35) - rrt(110) * density(08) 
  pd(38,08) = pd(38,08) + rrt(110) * density(35) 
  pd(38,35) = pd(38,35) + rrt(110) * density(08) 
  pd(02,03) = pd(02,03) + rrt(111) * density(35) 
  pd(02,35) = pd(02,35) + rrt(111) * density(03) 
  pd(03,03) = pd(03,03) - rrt(111) * density(35) 
  pd(03,35) = pd(03,35) - rrt(111) * density(03) 
  pd(35,03) = pd(35,03) - rrt(111) * density(35) 
  pd(35,35) = pd(35,35) - rrt(111) * density(03) 
  pd(39,03) = pd(39,03) + rrt(111) * density(35) 
  pd(39,35) = pd(39,35) + rrt(111) * density(03) 
  pd(07,08) = pd(07,08) + rrt(112) * density(36) 
  pd(07,36) = pd(07,36) + rrt(112) * density(08) 
  pd(08,08) = pd(08,08) - rrt(112) * density(36) 
  pd(08,36) = pd(08,36) - rrt(112) * density(08) 
  pd(36,08) = pd(36,08) - rrt(112) * density(36) 
  pd(36,36) = pd(36,36) - rrt(112) * density(08) 
  pd(37,08) = pd(37,08) + rrt(112) * density(36) 
  pd(37,36) = pd(37,36) + rrt(112) * density(08) 
  pd(06,08) = pd(06,08) + rrt(113) * density(36) 
  pd(06,36) = pd(06,36) + rrt(113) * density(08) 
  pd(08,08) = pd(08,08) - rrt(113) * density(36) 
  pd(08,36) = pd(08,36) - rrt(113) * density(08) 
  pd(36,08) = pd(36,08) - rrt(113) * density(36) 
  pd(36,36) = pd(36,36) - rrt(113) * density(08) 
  pd(38,08) = pd(38,08) + rrt(113) * density(36) 
  pd(38,36) = pd(38,36) + rrt(113) * density(08) 
  pd(04,05) = pd(04,05) + rrt(114) * density(36) 
  pd(04,36) = pd(04,36) + rrt(114) * density(05) 
  pd(05,05) = pd(05,05) - rrt(114) * density(36) 
  pd(05,36) = pd(05,36) - rrt(114) * density(05) 
  pd(36,05) = pd(36,05) - rrt(114) * density(36) 
  pd(36,36) = pd(36,36) - rrt(114) * density(05) 
  pd(37,05) = pd(37,05) + rrt(114) * density(36) 
  pd(37,36) = pd(37,36) + rrt(114) * density(05) 
  pd(07,08) = pd(07,08) + rrt(115) * density(37) 
  pd(07,37) = pd(07,37) + rrt(115) * density(08) 
  pd(08,08) = pd(08,08) - rrt(115) * density(37) 
  pd(08,37) = pd(08,37) - rrt(115) * density(08) 
  pd(37,08) = pd(37,08) - rrt(115) * density(37) 
  pd(37,37) = pd(37,37) - rrt(115) * density(08) 
  pd(38,08) = pd(38,08) + rrt(115) * density(37) 
  pd(38,37) = pd(38,37) + rrt(115) * density(08) 
  pd(03,08) = pd(03,08) + rrt(116) * density(39) 
  pd(03,39) = pd(03,39) + rrt(116) * density(08) 
  pd(08,08) = pd(08,08) - rrt(116) * density(39) 
  pd(08,39) = pd(08,39) - rrt(116) * density(08) 
  pd(38,08) = pd(38,08) + rrt(116) * density(39) 
  pd(38,39) = pd(38,39) + rrt(116) * density(08) 
  pd(39,08) = pd(39,08) - rrt(116) * density(39) 
  pd(39,39) = pd(39,39) - rrt(116) * density(08) 
  pd(02,03) = pd(02,03) + rrt(117) * 2.0d0
  pd(03,03) = pd(03,03) - rrt(117) 
  pd(02,03) = pd(02,03) + rrt(118) * density(04) 
  pd(02,04) = pd(02,04) + rrt(118) * density(03) 
  pd(03,03) = pd(03,03) - rrt(118) * density(04) 
  pd(03,04) = pd(03,04) - rrt(118) * density(03) 
  pd(04,03) = pd(04,03) - rrt(118) * density(04) 
  pd(04,04) = pd(04,04) - rrt(118) * density(03) 
  pd(06,03) = pd(06,03) + rrt(118) * density(04) 
  pd(06,04) = pd(06,04) + rrt(118) * density(03) 
  pd(04,03) = pd(04,03) + rrt(119) * density(05) * 2.0d0
  pd(04,05) = pd(04,05) + rrt(119) * density(03) * 2.0d0
  pd(05,03) = pd(05,03) - rrt(119) * density(05) 
  pd(05,05) = pd(05,05) - rrt(119) * density(03) 
  pd(02,13) = pd(02,13) + rrt(120) 
  pd(13,13) = pd(13,13) - rrt(120) 
  pd(02,03) = pd(02,03) + rrt(121) * density(13) 
  pd(02,13) = pd(02,13) + rrt(121) * density(03) 
  pd(13,03) = pd(13,03) - rrt(121) * density(13) 
  pd(13,13) = pd(13,13) - rrt(121) * density(03) 
  pd(04,05) = pd(04,05) + rrt(122) * density(13) 
  pd(04,13) = pd(04,13) + rrt(122) * density(05) 
  pd(05,05) = pd(05,05) - rrt(122) * density(13) 
  pd(05,13) = pd(05,13) - rrt(122) * density(05) 
  pd(06,05) = pd(06,05) + rrt(122) * density(13) 
  pd(06,13) = pd(06,13) + rrt(122) * density(05) 
  pd(13,05) = pd(13,05) - rrt(122) * density(13) 
  pd(13,13) = pd(13,13) - rrt(122) * density(05) 
  pd(06,08) = pd(06,08) + rrt(123) * density(13) 
  pd(06,13) = pd(06,13) + rrt(123) * density(08) 
  pd(07,08) = pd(07,08) + rrt(123) * density(13) 
  pd(07,13) = pd(07,13) + rrt(123) * density(08) 
  pd(08,08) = pd(08,08) - rrt(123) * density(13) 
  pd(08,13) = pd(08,13) - rrt(123) * density(08) 
  pd(13,08) = pd(13,08) - rrt(123) * density(13) 
  pd(13,13) = pd(13,13) - rrt(123) * density(08) 
  pd(02,03) = pd(02,03) + rrt(124) * density(14) 
  pd(02,14) = pd(02,14) + rrt(124) * density(03) 
  pd(14,03) = pd(14,03) - rrt(124) * density(14) 
  pd(14,14) = pd(14,14) - rrt(124) * density(03) 
  pd(13,02) = pd(13,02) + rrt(125) * density(14) 
  pd(13,14) = pd(13,14) + rrt(125) * density(02) 
  pd(14,02) = pd(14,02) - rrt(125) * density(14) 
  pd(14,14) = pd(14,14) - rrt(125) * density(02) 
  pd(04,05) = pd(04,05) + rrt(126) * density(14) 
  pd(04,14) = pd(04,14) + rrt(126) * density(05) 
  pd(05,05) = pd(05,05) - rrt(126) * density(14) 
  pd(05,14) = pd(05,14) - rrt(126) * density(05) 
  pd(06,05) = pd(06,05) + rrt(126) * density(14) 
  pd(06,14) = pd(06,14) + rrt(126) * density(05) 
  pd(14,05) = pd(14,05) - rrt(126) * density(14) 
  pd(14,14) = pd(14,14) - rrt(126) * density(05) 
  pd(03,05) = pd(03,05) + rrt(127) * density(23) 
  pd(03,23) = pd(03,23) + rrt(127) * density(05) 
  pd(04,05) = pd(04,05) + rrt(127) * density(23) * 2.0d0
  pd(04,23) = pd(04,23) + rrt(127) * density(05) * 2.0d0
  pd(05,05) = pd(05,05) - rrt(127) * density(23) 
  pd(05,23) = pd(05,23) - rrt(127) * density(05) 
  pd(23,05) = pd(23,05) - rrt(127) * density(23) 
  pd(23,23) = pd(23,23) - rrt(127) * density(05) 
  pd(23,03) = pd(23,03) - rrt(128) * density(23) 
  pd(23,23) = pd(23,23) - rrt(128) * density(03) 
  pd(24,03) = pd(24,03) + rrt(128) * density(23) 
  pd(24,23) = pd(24,23) + rrt(128) * density(03) 
  pd(03,04) = pd(03,04) + rrt(129) * density(23) 
  pd(03,23) = pd(03,23) + rrt(129) * density(04) 
  pd(23,04) = pd(23,04) - rrt(129) * density(23) 
  pd(23,23) = pd(23,23) - rrt(129) * density(04) 
  pd(03,02) = pd(03,02) + rrt(130) * density(23) 
  pd(03,23) = pd(03,23) + rrt(130) * density(02) 
  pd(23,02) = pd(23,02) - rrt(130) * density(23) 
  pd(23,23) = pd(23,23) - rrt(130) * density(02) 
  pd(03,03) = pd(03,03) + rrt(131) * density(23) 
  pd(03,23) = pd(03,23) + rrt(131) * density(03) 
  pd(23,03) = pd(23,03) - rrt(131) * density(23) 
  pd(23,23) = pd(23,23) - rrt(131) * density(03) 
  pd(01,23) = pd(01,23) + rrt(132) * density(23) * 2.0d0
  pd(03,23) = pd(03,23) + rrt(132) * density(23) * 2.0d0
  pd(23,23) = pd(23,23) - rrt(132) * density(23) * 4.0d0
  pd(32,23) = pd(32,23) + rrt(132) * density(23) * 2.0d0
  pd(01,23) = pd(01,23) + rrt(133) * density(23) * 2.0d0
  pd(23,23) = pd(23,23) - rrt(133) * density(23) * 4.0d0
  pd(34,23) = pd(34,23) + rrt(133) * density(23) * 2.0d0
  pd(02,04) = pd(02,04) + rrt(134) * density(23) 
  pd(02,23) = pd(02,23) + rrt(134) * density(04) 
  pd(04,04) = pd(04,04) - rrt(134) * density(23) 
  pd(04,23) = pd(04,23) - rrt(134) * density(04) 
  pd(06,04) = pd(06,04) + rrt(134) * density(23) 
  pd(06,23) = pd(06,23) + rrt(134) * density(04) 
  pd(23,04) = pd(23,04) - rrt(134) * density(23) 
  pd(23,23) = pd(23,23) - rrt(134) * density(04) 
  pd(23,03) = pd(23,03) - rrt(135) * density(23) 
  pd(23,23) = pd(23,23) - rrt(135) * density(03) 
  pd(26,03) = pd(26,03) + rrt(135) * density(23) 
  pd(26,23) = pd(26,23) + rrt(135) * density(03) 
  pd(01,23) = pd(01,23) + rrt(136) * density(25) 
  pd(01,25) = pd(01,25) + rrt(136) * density(23) 
  pd(23,23) = pd(23,23) - rrt(136) * density(25) 
  pd(23,25) = pd(23,25) - rrt(136) * density(23) 
  pd(25,23) = pd(25,23) - rrt(136) * density(25) 
  pd(25,25) = pd(25,25) - rrt(136) * density(23) 
  pd(34,23) = pd(34,23) + rrt(136) * density(25) 
  pd(34,25) = pd(34,25) + rrt(136) * density(23) 
  pd(03,02) = pd(03,02) + rrt(137) * density(25) 
  pd(03,25) = pd(03,25) + rrt(137) * density(02) 
  pd(25,02) = pd(25,02) - rrt(137) * density(25) 
  pd(25,25) = pd(25,25) - rrt(137) * density(02) 
  pd(02,02) = pd(02,02) - rrt(138) * density(25) 
  pd(02,25) = pd(02,25) - rrt(138) * density(02) 
  pd(03,02) = pd(03,02) + rrt(138) * density(25) 
  pd(03,25) = pd(03,25) + rrt(138) * density(02) 
  pd(14,02) = pd(14,02) + rrt(138) * density(25) 
  pd(14,25) = pd(14,25) + rrt(138) * density(02) 
  pd(25,02) = pd(25,02) - rrt(138) * density(25) 
  pd(25,25) = pd(25,25) - rrt(138) * density(02) 
  pd(03,03) = pd(03,03) + rrt(139) * density(25) 
  pd(03,25) = pd(03,25) + rrt(139) * density(03) 
  pd(25,03) = pd(25,03) - rrt(139) * density(25) 
  pd(25,25) = pd(25,25) - rrt(139) * density(03) 
  pd(03,25) = pd(03,25) + rrt(140) * density(25) * 2.0d0
  pd(24,25) = pd(24,25) + rrt(140) * density(25) * 2.0d0
  pd(25,25) = pd(25,25) - rrt(140) * density(25) * 4.0d0
  pd(03,25) = pd(03,25) + rrt(141) * density(25) * 2.0d0
  pd(25,25) = pd(25,25) - rrt(141) * density(25) * 4.0d0
  pd(26,25) = pd(26,25) + rrt(141) * density(25) * 2.0d0
  pd(03,25) = pd(03,25) + rrt(142) * density(25) * 2.0d0
  pd(25,25) = pd(25,25) - rrt(142) * density(25) * 2.0d0
  pd(03,04) = pd(03,04) + rrt(143) * density(25) 
  pd(03,25) = pd(03,25) + rrt(143) * density(04) 
  pd(25,04) = pd(25,04) - rrt(143) * density(25) 
  pd(25,25) = pd(25,25) - rrt(143) * density(04) 
  pd(03,05) = pd(03,05) + rrt(144) * density(25) 
  pd(03,25) = pd(03,25) + rrt(144) * density(05) 
  pd(04,05) = pd(04,05) + rrt(144) * density(25) * 2.0d0
  pd(04,25) = pd(04,25) + rrt(144) * density(05) * 2.0d0
  pd(05,05) = pd(05,05) - rrt(144) * density(25) 
  pd(05,25) = pd(05,25) - rrt(144) * density(05) 
  pd(25,05) = pd(25,05) - rrt(144) * density(25) 
  pd(25,25) = pd(25,25) - rrt(144) * density(05) 
  pd(03,08) = pd(03,08) + rrt(145) * density(25) 
  pd(03,25) = pd(03,25) + rrt(145) * density(08) 
  pd(25,08) = pd(25,08) - rrt(145) * density(25) 
  pd(25,25) = pd(25,25) - rrt(145) * density(08) 
  pd(01,23) = pd(01,23) + rrt(146) * density(25) 
  pd(01,25) = pd(01,25) + rrt(146) * density(23) 
  pd(03,23) = pd(03,23) + rrt(146) * density(25) 
  pd(03,25) = pd(03,25) + rrt(146) * density(23) 
  pd(23,23) = pd(23,23) - rrt(146) * density(25) 
  pd(23,25) = pd(23,25) - rrt(146) * density(23) 
  pd(25,23) = pd(25,23) - rrt(146) * density(25) 
  pd(25,25) = pd(25,25) - rrt(146) * density(23) 
  pd(32,23) = pd(32,23) + rrt(146) * density(25) 
  pd(32,25) = pd(32,25) + rrt(146) * density(23) 
  pd(01,23) = pd(01,23) + rrt(147) * density(25) 
  pd(01,25) = pd(01,25) + rrt(147) * density(23) 
  pd(23,23) = pd(23,23) - rrt(147) * density(25) 
  pd(23,25) = pd(23,25) - rrt(147) * density(23) 
  pd(25,23) = pd(25,23) - rrt(147) * density(25) 
  pd(25,25) = pd(25,25) - rrt(147) * density(23) 
  pd(34,23) = pd(34,23) + rrt(147) * density(25) 
  pd(34,25) = pd(34,25) + rrt(147) * density(23) 
  pd(03,20) = pd(03,20) + rrt(148) * density(25) 
  pd(03,25) = pd(03,25) + rrt(148) * density(20) 
  pd(20,20) = pd(20,20) - rrt(148) * density(25) 
  pd(20,25) = pd(20,25) - rrt(148) * density(20) 
  pd(24,20) = pd(24,20) + rrt(148) * density(25) 
  pd(24,25) = pd(24,25) + rrt(148) * density(20) 
  pd(25,20) = pd(25,20) - rrt(148) * density(25) 
  pd(25,25) = pd(25,25) - rrt(148) * density(20) 
  pd(15,21) = pd(15,21) + rrt(149) * density(25) 
  pd(15,25) = pd(15,25) + rrt(149) * density(21) 
  pd(21,21) = pd(21,21) - rrt(149) * density(25) 
  pd(21,25) = pd(21,25) - rrt(149) * density(21) 
  pd(24,21) = pd(24,21) + rrt(149) * density(25) 
  pd(24,25) = pd(24,25) + rrt(149) * density(21) 
  pd(25,21) = pd(25,21) - rrt(149) * density(25) 
  pd(25,25) = pd(25,25) - rrt(149) * density(21) 
  pd(16,22) = pd(16,22) + rrt(150) * density(25) 
  pd(16,25) = pd(16,25) + rrt(150) * density(22) 
  pd(22,22) = pd(22,22) - rrt(150) * density(25) 
  pd(22,25) = pd(22,25) - rrt(150) * density(22) 
  pd(24,22) = pd(24,22) + rrt(150) * density(25) 
  pd(24,25) = pd(24,25) + rrt(150) * density(22) 
  pd(25,22) = pd(25,22) - rrt(150) * density(25) 
  pd(25,25) = pd(25,25) - rrt(150) * density(22) 
  pd(02,25) = pd(02,25) + rrt(151) * density(25) * 4.0d0
  pd(03,25) = pd(03,25) + rrt(151) * density(25) * 2.0d0
  pd(25,25) = pd(25,25) - rrt(151) * density(25) * 4.0d0
  pd(03,08) = pd(03,08) + rrt(152) * density(25) 
  pd(03,25) = pd(03,25) + rrt(152) * density(08) 
  pd(04,08) = pd(04,08) + rrt(152) * density(25) 
  pd(04,25) = pd(04,25) + rrt(152) * density(08) 
  pd(07,08) = pd(07,08) + rrt(152) * density(25) 
  pd(07,25) = pd(07,25) + rrt(152) * density(08) 
  pd(08,08) = pd(08,08) - rrt(152) * density(25) 
  pd(08,25) = pd(08,25) - rrt(152) * density(08) 
  pd(25,08) = pd(25,08) - rrt(152) * density(25) 
  pd(25,25) = pd(25,25) - rrt(152) * density(08) 
  pd(02,04) = pd(02,04) + rrt(153) * density(25) 
  pd(02,25) = pd(02,25) + rrt(153) * density(04) 
  pd(04,04) = pd(04,04) - rrt(153) * density(25) 
  pd(04,25) = pd(04,25) - rrt(153) * density(04) 
  pd(06,04) = pd(06,04) + rrt(153) * density(25) 
  pd(06,25) = pd(06,25) + rrt(153) * density(04) 
  pd(25,04) = pd(25,04) - rrt(153) * density(25) 
  pd(25,25) = pd(25,25) - rrt(153) * density(04) 
  pd(24,05) = pd(24,05) - rrt(154) * density(24) 
  pd(24,24) = pd(24,24) - rrt(154) * density(05) 
  pd(25,05) = pd(25,05) + rrt(154) * density(24) 
  pd(25,24) = pd(25,24) + rrt(154) * density(05) 
  pd(03,03) = pd(03,03) + rrt(155) * density(24) 
  pd(03,24) = pd(03,24) + rrt(155) * density(03) 
  pd(24,03) = pd(24,03) - rrt(155) * density(24) 
  pd(24,24) = pd(24,24) - rrt(155) * density(03) 
  pd(24,03) = pd(24,03) - rrt(156) * density(24) 
  pd(24,24) = pd(24,24) - rrt(156) * density(03) 
  pd(25,03) = pd(25,03) + rrt(156) * density(24) 
  pd(25,24) = pd(25,24) + rrt(156) * density(03) 
  pd(03,03) = pd(03,03) - rrt(157) * density(24) 
  pd(03,24) = pd(03,24) - rrt(157) * density(03) 
  pd(20,03) = pd(20,03) + rrt(157) * density(24) 
  pd(20,24) = pd(20,24) + rrt(157) * density(03) 
  pd(24,03) = pd(24,03) - rrt(157) * density(24) 
  pd(24,24) = pd(24,24) - rrt(157) * density(03) 
  pd(25,03) = pd(25,03) + rrt(157) * density(24) 
  pd(25,24) = pd(25,24) + rrt(157) * density(03) 
  pd(15,15) = pd(15,15) - rrt(158) * density(24) 
  pd(15,24) = pd(15,24) - rrt(158) * density(15) 
  pd(21,15) = pd(21,15) + rrt(158) * density(24) 
  pd(21,24) = pd(21,24) + rrt(158) * density(15) 
  pd(24,15) = pd(24,15) - rrt(158) * density(24) 
  pd(24,24) = pd(24,24) - rrt(158) * density(15) 
  pd(25,15) = pd(25,15) + rrt(158) * density(24) 
  pd(25,24) = pd(25,24) + rrt(158) * density(15) 
  pd(16,16) = pd(16,16) - rrt(159) * density(24) 
  pd(16,24) = pd(16,24) - rrt(159) * density(16) 
  pd(22,16) = pd(22,16) + rrt(159) * density(24) 
  pd(22,24) = pd(22,24) + rrt(159) * density(16) 
  pd(24,16) = pd(24,16) - rrt(159) * density(24) 
  pd(24,24) = pd(24,24) - rrt(159) * density(16) 
  pd(25,16) = pd(25,16) + rrt(159) * density(24) 
  pd(25,24) = pd(25,24) + rrt(159) * density(16) 
  pd(02,04) = pd(02,04) + rrt(160) * density(24) 
  pd(02,24) = pd(02,24) + rrt(160) * density(04) 
  pd(04,04) = pd(04,04) - rrt(160) * density(24) 
  pd(04,24) = pd(04,24) - rrt(160) * density(04) 
  pd(06,04) = pd(06,04) + rrt(160) * density(24) 
  pd(06,24) = pd(06,24) + rrt(160) * density(04) 
  pd(24,04) = pd(24,04) - rrt(160) * density(24) 
  pd(24,24) = pd(24,24) - rrt(160) * density(04) 
  pd(23,02) = pd(23,02) + rrt(161) * density(24) 
  pd(23,24) = pd(23,24) + rrt(161) * density(02) 
  pd(24,02) = pd(24,02) - rrt(161) * density(24) 
  pd(24,24) = pd(24,24) - rrt(161) * density(02) 
  pd(24,02) = pd(24,02) - rrt(162) * density(24) 
  pd(24,24) = pd(24,24) - rrt(162) * density(02) 
  pd(25,02) = pd(25,02) + rrt(162) * density(24) 
  pd(25,24) = pd(25,24) + rrt(162) * density(02) 
  pd(24,03) = pd(24,03) - rrt(163) * density(24) 
  pd(24,24) = pd(24,24) - rrt(163) * density(03) 
  pd(26,03) = pd(26,03) + rrt(163) * density(24) 
  pd(26,24) = pd(26,24) + rrt(163) * density(03) 
  pd(03,24) = pd(03,24) + rrt(164) * density(25) 
  pd(03,25) = pd(03,25) + rrt(164) * density(24) 
  pd(24,24) = pd(24,24) - rrt(164) * density(25) 
  pd(24,25) = pd(24,25) - rrt(164) * density(24) 
  pd(25,24) = pd(25,24) - rrt(164) * density(25) 
  pd(25,25) = pd(25,25) - rrt(164) * density(24) 
  pd(26,24) = pd(26,24) + rrt(164) * density(25) 
  pd(26,25) = pd(26,25) + rrt(164) * density(24) 
  pd(23,03) = pd(23,03) + rrt(165) * density(26) 
  pd(23,26) = pd(23,26) + rrt(165) * density(03) 
  pd(26,03) = pd(26,03) - rrt(165) * density(26) 
  pd(26,26) = pd(26,26) - rrt(165) * density(03) 
  pd(24,02) = pd(24,02) + rrt(166) * density(26) 
  pd(24,26) = pd(24,26) + rrt(166) * density(02) 
  pd(26,02) = pd(26,02) - rrt(166) * density(26) 
  pd(26,26) = pd(26,26) - rrt(166) * density(02) 
  pd(03,03) = pd(03,03) - rrt(167) * density(26) 
  pd(03,26) = pd(03,26) - rrt(167) * density(03) 
  pd(24,03) = pd(24,03) + rrt(167) * density(26) 
  pd(24,26) = pd(24,26) + rrt(167) * density(03) 
  pd(25,03) = pd(25,03) + rrt(167) * density(26) 
  pd(25,26) = pd(25,26) + rrt(167) * density(03) 
  pd(26,03) = pd(26,03) - rrt(167) * density(26) 
  pd(26,26) = pd(26,26) - rrt(167) * density(03) 
  pd(03,03) = pd(03,03) + rrt(168) * density(26) 
  pd(03,26) = pd(03,26) + rrt(168) * density(03) 
  pd(26,03) = pd(26,03) - rrt(168) * density(26) 
  pd(26,26) = pd(26,26) - rrt(168) * density(03) 
  pd(24,03) = pd(24,03) + rrt(169) * density(26) 
  pd(24,26) = pd(24,26) + rrt(169) * density(03) 
  pd(26,03) = pd(26,03) - rrt(169) * density(26) 
  pd(26,26) = pd(26,26) - rrt(169) * density(03) 
  pd(02,04) = pd(02,04) + rrt(170) * density(26) 
  pd(02,26) = pd(02,26) + rrt(170) * density(04) 
  pd(04,04) = pd(04,04) - rrt(170) * density(26) 
  pd(04,26) = pd(04,26) - rrt(170) * density(04) 
  pd(06,04) = pd(06,04) + rrt(170) * density(26) 
  pd(06,26) = pd(06,26) + rrt(170) * density(04) 
  pd(26,04) = pd(26,04) - rrt(170) * density(26) 
  pd(26,26) = pd(26,26) - rrt(170) * density(04) 
  pd(02,02) = pd(02,02) - rrt(171) * density(07) 
  pd(02,07) = pd(02,07) - rrt(171) * density(02) 
  pd(03,02) = pd(03,02) + rrt(171) * density(07) 
  pd(03,07) = pd(03,07) + rrt(171) * density(02) 
  pd(04,02) = pd(04,02) + rrt(171) * density(07) * 2.0d0
  pd(04,07) = pd(04,07) + rrt(171) * density(02) * 2.0d0
  pd(07,02) = pd(07,02) - rrt(171) * density(07) 
  pd(07,07) = pd(07,07) - rrt(171) * density(02) 
  pd(02,02) = pd(02,02) - rrt(172) * density(07) 
  pd(02,07) = pd(02,07) - rrt(172) * density(02) 
  pd(03,02) = pd(03,02) + rrt(172) * density(07) 
  pd(03,07) = pd(03,07) + rrt(172) * density(02) 
  pd(05,02) = pd(05,02) + rrt(172) * density(07) 
  pd(05,07) = pd(05,07) + rrt(172) * density(02) 
  pd(07,02) = pd(07,02) - rrt(172) * density(07) 
  pd(07,07) = pd(07,07) - rrt(172) * density(02) 
  pd(02,02) = pd(02,02) + rrt(173) * density(06) 
  pd(02,06) = pd(02,06) + rrt(173) * density(02) 
  pd(04,02) = pd(04,02) + rrt(173) * density(06) 
  pd(04,06) = pd(04,06) + rrt(173) * density(02) 
  pd(06,02) = pd(06,02) - rrt(173) * density(06) 
  pd(06,06) = pd(06,06) - rrt(173) * density(02) 
  pd(02,02) = pd(02,02) - rrt(174) * density(06) 
  pd(02,06) = pd(02,06) - rrt(174) * density(02) 
  pd(03,02) = pd(03,02) + rrt(174) * density(06) 
  pd(03,06) = pd(03,06) + rrt(174) * density(02) 
  pd(04,02) = pd(04,02) + rrt(174) * density(06) 
  pd(04,06) = pd(04,06) + rrt(174) * density(02) 
  pd(06,02) = pd(06,02) - rrt(174) * density(06) 
  pd(06,06) = pd(06,06) - rrt(174) * density(02) 
  pd(02,02) = pd(02,02) - rrt(175) * density(12) 
  pd(02,12) = pd(02,12) - rrt(175) * density(02) 
  pd(04,02) = pd(04,02) + rrt(175) * density(12) 
  pd(04,12) = pd(04,12) + rrt(175) * density(02) 
  pd(06,02) = pd(06,02) + rrt(175) * density(12) 
  pd(06,12) = pd(06,12) + rrt(175) * density(02) 
  pd(12,02) = pd(12,02) - rrt(175) * density(12) 
  pd(12,12) = pd(12,12) - rrt(175) * density(02) 
  pd(02,02) = pd(02,02) - rrt(176) * density(09) 
  pd(02,09) = pd(02,09) - rrt(176) * density(02) 
  pd(04,02) = pd(04,02) + rrt(176) * density(09) 
  pd(04,09) = pd(04,09) + rrt(176) * density(02) 
  pd(06,02) = pd(06,02) + rrt(176) * density(09) 
  pd(06,09) = pd(06,09) + rrt(176) * density(02) 
  pd(09,02) = pd(09,02) - rrt(176) * density(09) 
  pd(09,09) = pd(09,09) - rrt(176) * density(02) 
  pd(02,02) = pd(02,02) - rrt(177) * density(10) 
  pd(02,10) = pd(02,10) - rrt(177) * density(02) 
  pd(04,02) = pd(04,02) + rrt(177) * density(10) 
  pd(04,10) = pd(04,10) + rrt(177) * density(02) 
  pd(06,02) = pd(06,02) + rrt(177) * density(10) 
  pd(06,10) = pd(06,10) + rrt(177) * density(02) 
  pd(10,02) = pd(10,02) - rrt(177) * density(10) 
  pd(10,10) = pd(10,10) - rrt(177) * density(02) 
  pd(02,02) = pd(02,02) - rrt(178) * density(11) 
  pd(02,11) = pd(02,11) - rrt(178) * density(02) 
  pd(04,02) = pd(04,02) + rrt(178) * density(11) 
  pd(04,11) = pd(04,11) + rrt(178) * density(02) 
  pd(06,02) = pd(06,02) + rrt(178) * density(11) 
  pd(06,11) = pd(06,11) + rrt(178) * density(02) 
  pd(11,02) = pd(11,02) - rrt(178) * density(11) 
  pd(11,11) = pd(11,11) - rrt(178) * density(02) 
  pd(01,02) = pd(01,02) + rrt(179) * density(02) * 2.0d0
  pd(02,02) = pd(02,02) - rrt(179) * density(02) * 4.0d0
  pd(32,02) = pd(32,02) + rrt(179) * density(02) * 2.0d0
  pd(02,04) = pd(02,04) + rrt(180) * density(06) 
  pd(02,06) = pd(02,06) + rrt(180) * density(04) 
  pd(04,04) = pd(04,04) - rrt(180) * density(06) 
  pd(04,06) = pd(04,06) - rrt(180) * density(04) 
  pd(05,04) = pd(05,04) + rrt(180) * density(06) 
  pd(05,06) = pd(05,06) + rrt(180) * density(04) 
  pd(06,04) = pd(06,04) - rrt(180) * density(06) 
  pd(06,06) = pd(06,06) - rrt(180) * density(04) 
  pd(04,04) = pd(04,04) - rrt(181) * density(07) 
  pd(04,07) = pd(04,07) - rrt(181) * density(04) 
  pd(05,04) = pd(05,04) + rrt(181) * density(07) 
  pd(05,07) = pd(05,07) + rrt(181) * density(04) 
  pd(06,04) = pd(06,04) + rrt(181) * density(07) 
  pd(06,07) = pd(06,07) + rrt(181) * density(04) 
  pd(07,04) = pd(07,04) - rrt(181) * density(07) 
  pd(07,07) = pd(07,07) - rrt(181) * density(04) 
  pd(04,04) = pd(04,04) - rrt(182) * density(08) 
  pd(04,08) = pd(04,08) - rrt(182) * density(04) 
  pd(05,04) = pd(05,04) + rrt(182) * density(08) 
  pd(05,08) = pd(05,08) + rrt(182) * density(04) 
  pd(07,04) = pd(07,04) + rrt(182) * density(08) 
  pd(07,08) = pd(07,08) + rrt(182) * density(04) 
  pd(08,04) = pd(08,04) - rrt(182) * density(08) 
  pd(08,08) = pd(08,08) - rrt(182) * density(04) 
  pd(04,05) = pd(04,05) + rrt(183) * density(07) 
  pd(04,07) = pd(04,07) + rrt(183) * density(05) 
  pd(05,05) = pd(05,05) - rrt(183) * density(07) 
  pd(05,07) = pd(05,07) - rrt(183) * density(05) 
  pd(07,05) = pd(07,05) - rrt(183) * density(07) 
  pd(07,07) = pd(07,07) - rrt(183) * density(05) 
  pd(08,05) = pd(08,05) + rrt(183) * density(07) 
  pd(08,07) = pd(08,07) + rrt(183) * density(05) 
  pd(04,05) = pd(04,05) + rrt(184) * density(06) 
  pd(04,06) = pd(04,06) + rrt(184) * density(05) 
  pd(05,05) = pd(05,05) - rrt(184) * density(06) 
  pd(05,06) = pd(05,06) - rrt(184) * density(05) 
  pd(06,05) = pd(06,05) - rrt(184) * density(06) 
  pd(06,06) = pd(06,06) - rrt(184) * density(05) 
  pd(07,05) = pd(07,05) + rrt(184) * density(06) 
  pd(07,06) = pd(07,06) + rrt(184) * density(05) 
  pd(04,04) = pd(04,04) + rrt(185) * density(05) * 2.0d0
  pd(04,05) = pd(04,05) + rrt(185) * density(04) * 2.0d0
  pd(05,04) = pd(05,04) - rrt(185) * density(05) 
  pd(05,05) = pd(05,05) - rrt(185) * density(04) 
  pd(04,03) = pd(04,03) + rrt(186) * density(05) * 2.0d0
  pd(04,05) = pd(04,05) + rrt(186) * density(03) * 2.0d0
  pd(05,03) = pd(05,03) - rrt(186) * density(05) 
  pd(05,05) = pd(05,05) - rrt(186) * density(03) 
  pd(04,05) = pd(04,05) + rrt(187) * density(05) * 4.0d0
  pd(05,05) = pd(05,05) - rrt(187) * density(05) * 2.0d0
  pd(02,06) = pd(02,06) + rrt(188) * density(06) * 2.0d0
  pd(06,06) = pd(06,06) - rrt(188) * density(06) * 4.0d0
  pd(07,06) = pd(07,06) + rrt(188) * density(06) * 2.0d0
  pd(02,06) = pd(02,06) + rrt(189) * density(07) 
  pd(02,07) = pd(02,07) + rrt(189) * density(06) 
  pd(06,06) = pd(06,06) - rrt(189) * density(07) 
  pd(06,07) = pd(06,07) - rrt(189) * density(06) 
  pd(07,06) = pd(07,06) - rrt(189) * density(07) 
  pd(07,07) = pd(07,07) - rrt(189) * density(06) 
  pd(08,06) = pd(08,06) + rrt(189) * density(07) 
  pd(08,07) = pd(08,07) + rrt(189) * density(06) 
  pd(03,06) = pd(03,06) + rrt(190) * density(06) * 2.0d0
  pd(05,06) = pd(05,06) + rrt(190) * density(06) * 2.0d0
  pd(06,06) = pd(06,06) - rrt(190) * density(06) * 4.0d0
  pd(03,06) = pd(03,06) + rrt(191) * density(06) * 2.0d0
  pd(04,06) = pd(04,06) + rrt(191) * density(06) * 4.0d0
  pd(06,06) = pd(06,06) - rrt(191) * density(06) * 4.0d0
  pd(02,06) = pd(02,06) + rrt(192) 
  pd(04,06) = pd(04,06) + rrt(192) 
  pd(06,06) = pd(06,06) - rrt(192) 
  pd(02,02) = pd(02,02) - rrt(193) * density(07) 
  pd(02,07) = pd(02,07) - rrt(193) * density(02) 
  pd(06,02) = pd(06,02) + rrt(193) * density(07) * 2.0d0
  pd(06,07) = pd(06,07) + rrt(193) * density(02) * 2.0d0
  pd(07,02) = pd(07,02) - rrt(193) * density(07) 
  pd(07,07) = pd(07,07) - rrt(193) * density(02) 
  pd(06,07) = pd(06,07) + rrt(194) * density(07) * 2.0d0
  pd(07,07) = pd(07,07) - rrt(194) * density(07) * 4.0d0
  pd(08,07) = pd(08,07) + rrt(194) * density(07) * 2.0d0
  pd(04,07) = pd(04,07) + rrt(195) 
  pd(06,07) = pd(06,07) + rrt(195) 
  pd(07,07) = pd(07,07) - rrt(195) 
  pd(04,07) = pd(04,07) + rrt(196) * density(09) 
  pd(04,09) = pd(04,09) + rrt(196) * density(07) 
  pd(07,07) = pd(07,07) - rrt(196) * density(09) 
  pd(07,09) = pd(07,09) - rrt(196) * density(07) 
  pd(08,07) = pd(08,07) + rrt(196) * density(09) 
  pd(08,09) = pd(08,09) + rrt(196) * density(07) 
  pd(09,07) = pd(09,07) - rrt(196) * density(09) 
  pd(09,09) = pd(09,09) - rrt(196) * density(07) 
  pd(04,07) = pd(04,07) + rrt(197) * density(10) 
  pd(04,10) = pd(04,10) + rrt(197) * density(07) 
  pd(07,07) = pd(07,07) - rrt(197) * density(10) 
  pd(07,10) = pd(07,10) - rrt(197) * density(07) 
  pd(08,07) = pd(08,07) + rrt(197) * density(10) 
  pd(08,10) = pd(08,10) + rrt(197) * density(07) 
  pd(10,07) = pd(10,07) - rrt(197) * density(10) 
  pd(10,10) = pd(10,10) - rrt(197) * density(07) 
  pd(04,07) = pd(04,07) + rrt(198) * density(11) 
  pd(04,11) = pd(04,11) + rrt(198) * density(07) 
  pd(07,07) = pd(07,07) - rrt(198) * density(11) 
  pd(07,11) = pd(07,11) - rrt(198) * density(07) 
  pd(08,07) = pd(08,07) + rrt(198) * density(11) 
  pd(08,11) = pd(08,11) + rrt(198) * density(07) 
  pd(11,07) = pd(11,07) - rrt(198) * density(11) 
  pd(11,11) = pd(11,11) - rrt(198) * density(07) 
  pd(06,06) = pd(06,06) - rrt(199) * density(08) 
  pd(06,08) = pd(06,08) - rrt(199) * density(06) 
  pd(07,06) = pd(07,06) + rrt(199) * density(08) * 2.0d0
  pd(07,08) = pd(07,08) + rrt(199) * density(06) * 2.0d0
  pd(08,06) = pd(08,06) - rrt(199) * density(08) 
  pd(08,08) = pd(08,08) - rrt(199) * density(06) 
  pd(04,08) = pd(04,08) + rrt(200) 
  pd(07,08) = pd(07,08) + rrt(200) 
  pd(08,08) = pd(08,08) - rrt(200) 
  pd(05,08) = pd(05,08) + rrt(201) 
  pd(06,08) = pd(06,08) + rrt(201) 
  pd(08,08) = pd(08,08) - rrt(201) 
  pd(02,02) = pd(02,02) - rrt(202) * density(02) * 4.0d0
  pd(03,02) = pd(03,02) + rrt(202) * density(02) * 2.0d0
  pd(02,02) = pd(02,02) - rrt(203) * density(02)**2 * 6.0d0
  pd(25,02) = pd(25,02) + rrt(203) * density(02)**2 * 3.0d0
  pd(02,02) = pd(02,02) - rrt(204) * density(02) * density(04) * 4.0d0
  pd(02,04) = pd(02,04) - rrt(204) * density(02)**2 * 2.0d0
  pd(25,02) = pd(25,02) + rrt(204) * density(02) * density(04) * 2.0d0
  pd(25,04) = pd(25,04) + rrt(204) * density(02)**2 
  pd(02,02) = pd(02,02) - rrt(205) * density(02) * density(03) * 4.0d0
  pd(02,03) = pd(02,03) - rrt(205) * density(02)**2 * 2.0d0
  pd(24,02) = pd(24,02) + rrt(205) * density(02) * density(03) * 2.0d0
  pd(24,03) = pd(24,03) + rrt(205) * density(02)**2 
  pd(02,02) = pd(02,02) - rrt(206) * density(02) * density(05) * 4.0d0
  pd(02,05) = pd(02,05) - rrt(206) * density(02)**2 * 2.0d0
  pd(24,02) = pd(24,02) + rrt(206) * density(02) * density(05) * 2.0d0
  pd(24,05) = pd(24,05) + rrt(206) * density(02)**2 
  pd(02,02) = pd(02,02) - rrt(207) * density(02)**2 * 6.0d0
  pd(24,02) = pd(24,02) + rrt(207) * density(02)**2 * 3.0d0
  pd(02,02) = pd(02,02) - rrt(208) * density(02) * density(04) * 4.0d0
  pd(02,04) = pd(02,04) - rrt(208) * density(02)**2 * 2.0d0
  pd(24,02) = pd(24,02) + rrt(208) * density(02) * density(04) * 2.0d0
  pd(24,04) = pd(24,04) + rrt(208) * density(02)**2 
  pd(02,02) = pd(02,02) - rrt(209) * density(02) * density(05) * 4.0d0
  pd(02,05) = pd(02,05) - rrt(209) * density(02)**2 * 2.0d0
  pd(03,02) = pd(03,02) + rrt(209) * density(02) * density(05) * 2.0d0
  pd(03,05) = pd(03,05) + rrt(209) * density(02)**2 
  pd(02,02) = pd(02,02) - rrt(210) * density(02) * density(03) * 4.0d0
  pd(02,03) = pd(02,03) - rrt(210) * density(02)**2 * 2.0d0
  pd(25,02) = pd(25,02) + rrt(210) * density(02) * density(03) * 2.0d0
  pd(25,03) = pd(25,03) + rrt(210) * density(02)**2 
  pd(02,02) = pd(02,02) - rrt(211) * density(02) * density(05) * 4.0d0
  pd(02,05) = pd(02,05) - rrt(211) * density(02)**2 * 2.0d0
  pd(25,02) = pd(25,02) + rrt(211) * density(02) * density(05) * 2.0d0
  pd(25,05) = pd(25,05) + rrt(211) * density(02)**2 
  pd(02,02) = pd(02,02) - rrt(212) * density(03) * density(05) 
  pd(02,03) = pd(02,03) - rrt(212) * density(02) * density(05) 
  pd(02,05) = pd(02,05) - rrt(212) * density(02) * density(03) 
  pd(05,02) = pd(05,02) - rrt(212) * density(03) * density(05) 
  pd(05,03) = pd(05,03) - rrt(212) * density(02) * density(05) 
  pd(05,05) = pd(05,05) - rrt(212) * density(02) * density(03) 
  pd(07,02) = pd(07,02) + rrt(212) * density(03) * density(05) 
  pd(07,03) = pd(07,03) + rrt(212) * density(02) * density(05) 
  pd(07,05) = pd(07,05) + rrt(212) * density(02) * density(03) 
  pd(02,02) = pd(02,02) - rrt(213) * density(05)**2 
  pd(02,05) = pd(02,05) - rrt(213) * density(02) * density(05) * 2.0d0
  pd(05,02) = pd(05,02) - rrt(213) * density(05)**2 
  pd(05,05) = pd(05,05) - rrt(213) * density(02) * density(05) * 2.0d0
  pd(07,02) = pd(07,02) + rrt(213) * density(05)**2 
  pd(07,05) = pd(07,05) + rrt(213) * density(02) * density(05) * 2.0d0
  pd(04,04) = pd(04,04) - rrt(214) * density(04) * density(05) * 4.0d0
  pd(04,05) = pd(04,05) - rrt(214) * density(04)**2 * 2.0d0
  pd(05,04) = pd(05,04) + rrt(214) * density(04) * density(05) * 2.0d0
  pd(05,05) = pd(05,05) + rrt(214) * density(04)**2 
  pd(04,03) = pd(04,03) - rrt(215) * density(04)**2 * 2.0d0
  pd(04,04) = pd(04,04) - rrt(215) * density(03) * density(04) * 4.0d0
  pd(05,03) = pd(05,03) + rrt(215) * density(04)**2 
  pd(05,04) = pd(05,04) + rrt(215) * density(03) * density(04) * 2.0d0
  pd(02,02) = pd(02,02) - rrt(216) * density(03) * density(04) 
  pd(02,03) = pd(02,03) - rrt(216) * density(02) * density(04) 
  pd(02,04) = pd(02,04) - rrt(216) * density(02) * density(03) 
  pd(04,02) = pd(04,02) - rrt(216) * density(03) * density(04) 
  pd(04,03) = pd(04,03) - rrt(216) * density(02) * density(04) 
  pd(04,04) = pd(04,04) - rrt(216) * density(02) * density(03) 
  pd(06,02) = pd(06,02) + rrt(216) * density(03) * density(04) 
  pd(06,03) = pd(06,03) + rrt(216) * density(02) * density(04) 
  pd(06,04) = pd(06,04) + rrt(216) * density(02) * density(03) 
  pd(02,02) = pd(02,02) - rrt(217) * density(04) * density(05) 
  pd(02,04) = pd(02,04) - rrt(217) * density(02) * density(05) 
  pd(02,05) = pd(02,05) - rrt(217) * density(02) * density(04) 
  pd(04,02) = pd(04,02) - rrt(217) * density(04) * density(05) 
  pd(04,04) = pd(04,04) - rrt(217) * density(02) * density(05) 
  pd(04,05) = pd(04,05) - rrt(217) * density(02) * density(04) 
  pd(06,02) = pd(06,02) + rrt(217) * density(04) * density(05) 
  pd(06,04) = pd(06,04) + rrt(217) * density(02) * density(05) 
  pd(06,05) = pd(06,05) + rrt(217) * density(02) * density(04) 
  pd(04,03) = pd(04,03) - rrt(218) * density(04) * density(06) 
  pd(04,04) = pd(04,04) - rrt(218) * density(03) * density(06) 
  pd(04,06) = pd(04,06) - rrt(218) * density(03) * density(04) 
  pd(06,03) = pd(06,03) - rrt(218) * density(04) * density(06) 
  pd(06,04) = pd(06,04) - rrt(218) * density(03) * density(06) 
  pd(06,06) = pd(06,06) - rrt(218) * density(03) * density(04) 
  pd(07,03) = pd(07,03) + rrt(218) * density(04) * density(06) 
  pd(07,04) = pd(07,04) + rrt(218) * density(03) * density(06) 
  pd(07,06) = pd(07,06) + rrt(218) * density(03) * density(04) 
  pd(04,04) = pd(04,04) - rrt(219) * density(05) * density(06) 
  pd(04,05) = pd(04,05) - rrt(219) * density(04) * density(06) 
  pd(04,06) = pd(04,06) - rrt(219) * density(04) * density(05) 
  pd(06,04) = pd(06,04) - rrt(219) * density(05) * density(06) 
  pd(06,05) = pd(06,05) - rrt(219) * density(04) * density(06) 
  pd(06,06) = pd(06,06) - rrt(219) * density(04) * density(05) 
  pd(07,04) = pd(07,04) + rrt(219) * density(05) * density(06) 
  pd(07,05) = pd(07,05) + rrt(219) * density(04) * density(06) 
  pd(07,06) = pd(07,06) + rrt(219) * density(04) * density(05) 
  pd(04,03) = pd(04,03) - rrt(220) * density(04) * density(07) 
  pd(04,04) = pd(04,04) - rrt(220) * density(03) * density(07) 
  pd(04,07) = pd(04,07) - rrt(220) * density(03) * density(04) 
  pd(07,03) = pd(07,03) - rrt(220) * density(04) * density(07) 
  pd(07,04) = pd(07,04) - rrt(220) * density(03) * density(07) 
  pd(07,07) = pd(07,07) - rrt(220) * density(03) * density(04) 
  pd(08,03) = pd(08,03) + rrt(220) * density(04) * density(07) 
  pd(08,04) = pd(08,04) + rrt(220) * density(03) * density(07) 
  pd(08,07) = pd(08,07) + rrt(220) * density(03) * density(04) 
  pd(04,04) = pd(04,04) - rrt(221) * density(05) * density(07) 
  pd(04,05) = pd(04,05) - rrt(221) * density(04) * density(07) 
  pd(04,07) = pd(04,07) - rrt(221) * density(04) * density(05) 
  pd(07,04) = pd(07,04) - rrt(221) * density(05) * density(07) 
  pd(07,05) = pd(07,05) - rrt(221) * density(04) * density(07) 
  pd(07,07) = pd(07,07) - rrt(221) * density(04) * density(05) 
  pd(08,04) = pd(08,04) + rrt(221) * density(05) * density(07) 
  pd(08,05) = pd(08,05) + rrt(221) * density(04) * density(07) 
  pd(08,07) = pd(08,07) + rrt(221) * density(04) * density(05) 
  pd(05,03) = pd(05,03) - rrt(222) * density(05) * density(06) 
  pd(05,05) = pd(05,05) - rrt(222) * density(03) * density(06) 
  pd(05,06) = pd(05,06) - rrt(222) * density(03) * density(05) 
  pd(06,03) = pd(06,03) - rrt(222) * density(05) * density(06) 
  pd(06,05) = pd(06,05) - rrt(222) * density(03) * density(06) 
  pd(06,06) = pd(06,06) - rrt(222) * density(03) * density(05) 
  pd(08,03) = pd(08,03) + rrt(222) * density(05) * density(06) 
  pd(08,05) = pd(08,05) + rrt(222) * density(03) * density(06) 
  pd(08,06) = pd(08,06) + rrt(222) * density(03) * density(05) 
  pd(05,05) = pd(05,05) - rrt(223) * density(05) * density(06) * 2.0d0
  pd(05,06) = pd(05,06) - rrt(223) * density(05)**2 
  pd(06,05) = pd(06,05) - rrt(223) * density(05) * density(06) * 2.0d0
  pd(06,06) = pd(06,06) - rrt(223) * density(05)**2 
  pd(08,05) = pd(08,05) + rrt(223) * density(05) * density(06) * 2.0d0
  pd(08,06) = pd(08,06) + rrt(223) * density(05)**2 
  pd(03,25) = pd(03,25) + rrt(224) 
  pd(25,25) = pd(25,25) - rrt(224) 
  pd(24,24) = pd(24,24) - rrt(225) 
  pd(25,24) = pd(25,24) + rrt(225) 
  pd(03,23) = pd(03,23) + rrt(226) 
  pd(23,23) = pd(23,23) - rrt(226) 
  pd(24,26) = pd(24,26) + rrt(227) 
  pd(26,26) = pd(26,26) - rrt(227) 
  pd(13,14) = pd(13,14) + rrt(228) 
  pd(14,14) = pd(14,14) - rrt(228) 
  pd(02,13) = pd(02,13) + rrt(229) 
  pd(13,13) = pd(13,13) - rrt(229) 
  pd(02,14) = pd(02,14) + rrt(230) 
  pd(14,14) = pd(14,14) - rrt(230) 
  pd(02,02) = pd(02,02) - rrt(231) * density(03) * density(32) 
  pd(02,03) = pd(02,03) - rrt(231) * density(02) * density(32) 
  pd(02,32) = pd(02,32) - rrt(231) * density(02) * density(03) 
  pd(32,02) = pd(32,02) - rrt(231) * density(03) * density(32) 
  pd(32,03) = pd(32,03) - rrt(231) * density(02) * density(32) 
  pd(32,32) = pd(32,32) - rrt(231) * density(02) * density(03) 
  pd(33,02) = pd(33,02) + rrt(231) * density(03) * density(32) 
  pd(33,03) = pd(33,03) + rrt(231) * density(02) * density(32) 
  pd(33,32) = pd(33,32) + rrt(231) * density(02) * density(03) 
  pd(03,03) = pd(03,03) - rrt(232) * density(03) * density(32) * 2.0d0
  pd(03,32) = pd(03,32) - rrt(232) * density(03)**2 
  pd(32,03) = pd(32,03) - rrt(232) * density(03) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(232) * density(03)**2 
  pd(34,03) = pd(34,03) + rrt(232) * density(03) * density(32) * 2.0d0
  pd(34,32) = pd(34,32) + rrt(232) * density(03)**2 
  pd(02,02) = pd(02,02) - rrt(233) * density(03) * density(31) 
  pd(02,03) = pd(02,03) - rrt(233) * density(02) * density(31) 
  pd(02,31) = pd(02,31) - rrt(233) * density(02) * density(03) 
  pd(31,02) = pd(31,02) - rrt(233) * density(03) * density(31) 
  pd(31,03) = pd(31,03) - rrt(233) * density(02) * density(31) 
  pd(31,31) = pd(31,31) - rrt(233) * density(02) * density(03) 
  pd(32,02) = pd(32,02) + rrt(233) * density(03) * density(31) 
  pd(32,03) = pd(32,03) + rrt(233) * density(02) * density(31) 
  pd(32,31) = pd(32,31) + rrt(233) * density(02) * density(03) 
  pd(03,03) = pd(03,03) - rrt(234) * density(03) * density(31) * 2.0d0
  pd(03,31) = pd(03,31) - rrt(234) * density(03)**2 
  pd(31,03) = pd(31,03) - rrt(234) * density(03) * density(31) * 2.0d0
  pd(31,31) = pd(31,31) - rrt(234) * density(03)**2 
  pd(33,03) = pd(33,03) + rrt(234) * density(03) * density(31) * 2.0d0
  pd(33,31) = pd(33,31) + rrt(234) * density(03)**2 
  pd(04,27) = pd(04,27) + rrt(235) * density(29) * 3.0d0
  pd(04,29) = pd(04,29) + rrt(235) * density(27) * 3.0d0
  pd(27,27) = pd(27,27) - rrt(235) * density(29) 
  pd(27,29) = pd(27,29) - rrt(235) * density(27) 
  pd(29,27) = pd(29,27) - rrt(235) * density(29) 
  pd(29,29) = pd(29,29) - rrt(235) * density(27) 
  pd(04,27) = pd(04,27) + rrt(236) * density(30) * 2.0d0
  pd(04,30) = pd(04,30) + rrt(236) * density(27) * 2.0d0
  pd(05,27) = pd(05,27) + rrt(236) * density(30) 
  pd(05,30) = pd(05,30) + rrt(236) * density(27) 
  pd(27,27) = pd(27,27) - rrt(236) * density(30) 
  pd(27,30) = pd(27,30) - rrt(236) * density(27) 
  pd(30,27) = pd(30,27) - rrt(236) * density(30) 
  pd(30,30) = pd(30,30) - rrt(236) * density(27) 
  pd(03,27) = pd(03,27) + rrt(237) * density(32) 
  pd(03,32) = pd(03,32) + rrt(237) * density(27) 
  pd(04,27) = pd(04,27) + rrt(237) * density(32) 
  pd(04,32) = pd(04,32) + rrt(237) * density(27) 
  pd(27,27) = pd(27,27) - rrt(237) * density(32) 
  pd(27,32) = pd(27,32) - rrt(237) * density(27) 
  pd(32,27) = pd(32,27) - rrt(237) * density(32) 
  pd(32,32) = pd(32,32) - rrt(237) * density(27) 
  pd(03,27) = pd(03,27) + rrt(238) * density(34) * 2.0d0
  pd(03,34) = pd(03,34) + rrt(238) * density(27) * 2.0d0
  pd(04,27) = pd(04,27) + rrt(238) * density(34) 
  pd(04,34) = pd(04,34) + rrt(238) * density(27) 
  pd(27,27) = pd(27,27) - rrt(238) * density(34) 
  pd(27,34) = pd(27,34) - rrt(238) * density(27) 
  pd(34,27) = pd(34,27) - rrt(238) * density(34) 
  pd(34,34) = pd(34,34) - rrt(238) * density(27) 
  pd(03,27) = pd(03,27) + rrt(239) * density(39) 
  pd(03,39) = pd(03,39) + rrt(239) * density(27) 
  pd(05,27) = pd(05,27) + rrt(239) * density(39) 
  pd(05,39) = pd(05,39) + rrt(239) * density(27) 
  pd(27,27) = pd(27,27) - rrt(239) * density(39) 
  pd(27,39) = pd(27,39) - rrt(239) * density(27) 
  pd(39,27) = pd(39,27) - rrt(239) * density(39) 
  pd(39,39) = pd(39,39) - rrt(239) * density(27) 
  pd(01,04) = pd(01,04) + rrt(240) * density(27) 
  pd(01,27) = pd(01,27) + rrt(240) * density(04) 
  pd(04,04) = pd(04,04) - rrt(240) * density(27) 
  pd(04,27) = pd(04,27) - rrt(240) * density(04) 
  pd(05,04) = pd(05,04) + rrt(240) * density(27) 
  pd(05,27) = pd(05,27) + rrt(240) * density(04) 
  pd(27,04) = pd(27,04) - rrt(240) * density(27) 
  pd(27,27) = pd(27,27) - rrt(240) * density(04) 
  pd(01,04) = pd(01,04) + rrt(241) * density(27) 
  pd(01,27) = pd(01,27) + rrt(241) * density(04) 
  pd(04,04) = pd(04,04) + rrt(241) * density(27) 
  pd(04,27) = pd(04,27) + rrt(241) * density(04) 
  pd(27,04) = pd(27,04) - rrt(241) * density(27) 
  pd(27,27) = pd(27,27) - rrt(241) * density(04) 
  pd(04,27) = pd(04,27) + rrt(242) * density(37) 
  pd(04,37) = pd(04,37) + rrt(242) * density(27) 
  pd(08,27) = pd(08,27) + rrt(242) * density(37) 
  pd(08,37) = pd(08,37) + rrt(242) * density(27) 
  pd(27,27) = pd(27,27) - rrt(242) * density(37) 
  pd(27,37) = pd(27,37) - rrt(242) * density(27) 
  pd(37,27) = pd(37,27) - rrt(242) * density(37) 
  pd(37,37) = pd(37,37) - rrt(242) * density(27) 
  pd(04,27) = pd(04,27) + rrt(243) * density(38) * 2.0d0
  pd(04,38) = pd(04,38) + rrt(243) * density(27) * 2.0d0
  pd(08,27) = pd(08,27) + rrt(243) * density(38) 
  pd(08,38) = pd(08,38) + rrt(243) * density(27) 
  pd(27,27) = pd(27,27) - rrt(243) * density(38) 
  pd(27,38) = pd(27,38) - rrt(243) * density(27) 
  pd(38,27) = pd(38,27) - rrt(243) * density(38) 
  pd(38,38) = pd(38,38) - rrt(243) * density(27) 
  pd(01,01) = pd(01,01) - rrt(244) * density(04) 
  pd(01,04) = pd(01,04) - rrt(244) * density(01) 
  pd(04,01) = pd(04,01) - rrt(244) * density(04) 
  pd(04,04) = pd(04,04) - rrt(244) * density(01) 
  pd(27,01) = pd(27,01) + rrt(244) * density(04) 
  pd(27,04) = pd(27,04) + rrt(244) * density(01) 
  pd(01,01) = pd(01,01) - rrt(245) * density(29) 
  pd(01,29) = pd(01,29) - rrt(245) * density(01) 
  pd(27,01) = pd(27,01) + rrt(245) * density(29) 
  pd(27,29) = pd(27,29) + rrt(245) * density(01) 
  pd(28,01) = pd(28,01) + rrt(245) * density(29) 
  pd(28,29) = pd(28,29) + rrt(245) * density(01) 
  pd(29,01) = pd(29,01) - rrt(245) * density(29) 
  pd(29,29) = pd(29,29) - rrt(245) * density(01) 
  pd(04,27) = pd(04,27) + rrt(246) * density(28) * 2.0d0
  pd(04,28) = pd(04,28) + rrt(246) * density(27) * 2.0d0
  pd(27,27) = pd(27,27) - rrt(246) * density(28) 
  pd(27,28) = pd(27,28) - rrt(246) * density(27) 
  pd(28,27) = pd(28,27) - rrt(246) * density(28) 
  pd(28,28) = pd(28,28) - rrt(246) * density(27) 
  pd(04,27) = pd(04,27) + rrt(247) * density(29) 
  pd(04,29) = pd(04,29) + rrt(247) * density(27) 
  pd(05,27) = pd(05,27) + rrt(247) * density(29) 
  pd(05,29) = pd(05,29) + rrt(247) * density(27) 
  pd(27,27) = pd(27,27) - rrt(247) * density(29) 
  pd(27,29) = pd(27,29) - rrt(247) * density(27) 
  pd(29,27) = pd(29,27) - rrt(247) * density(29) 
  pd(29,29) = pd(29,29) - rrt(247) * density(27) 
  pd(04,27) = pd(04,27) + rrt(248) * density(30) * 2.0d0
  pd(04,30) = pd(04,30) + rrt(248) * density(27) * 2.0d0
  pd(05,27) = pd(05,27) + rrt(248) * density(30) 
  pd(05,30) = pd(05,30) + rrt(248) * density(27) 
  pd(27,27) = pd(27,27) - rrt(248) * density(30) 
  pd(27,30) = pd(27,30) - rrt(248) * density(27) 
  pd(30,27) = pd(30,27) - rrt(248) * density(30) 
  pd(30,30) = pd(30,30) - rrt(248) * density(27) 
  pd(04,03) = pd(04,03) + rrt(249) * density(27) * density(29) 
  pd(04,27) = pd(04,27) + rrt(249) * density(03) * density(29) 
  pd(04,29) = pd(04,29) + rrt(249) * density(03) * density(27) 
  pd(05,03) = pd(05,03) + rrt(249) * density(27) * density(29) 
  pd(05,27) = pd(05,27) + rrt(249) * density(03) * density(29) 
  pd(05,29) = pd(05,29) + rrt(249) * density(03) * density(27) 
  pd(27,03) = pd(27,03) - rrt(249) * density(27) * density(29) 
  pd(27,27) = pd(27,27) - rrt(249) * density(03) * density(29) 
  pd(27,29) = pd(27,29) - rrt(249) * density(03) * density(27) 
  pd(29,03) = pd(29,03) - rrt(249) * density(27) * density(29) 
  pd(29,27) = pd(29,27) - rrt(249) * density(03) * density(29) 
  pd(29,29) = pd(29,29) - rrt(249) * density(03) * density(27) 
  pd(04,05) = pd(04,05) + rrt(250) * density(27) * density(29) 
  pd(04,27) = pd(04,27) + rrt(250) * density(05) * density(29) 
  pd(04,29) = pd(04,29) + rrt(250) * density(05) * density(27) 
  pd(05,05) = pd(05,05) + rrt(250) * density(27) * density(29) 
  pd(05,27) = pd(05,27) + rrt(250) * density(05) * density(29) 
  pd(05,29) = pd(05,29) + rrt(250) * density(05) * density(27) 
  pd(27,05) = pd(27,05) - rrt(250) * density(27) * density(29) 
  pd(27,27) = pd(27,27) - rrt(250) * density(05) * density(29) 
  pd(27,29) = pd(27,29) - rrt(250) * density(05) * density(27) 
  pd(29,05) = pd(29,05) - rrt(250) * density(27) * density(29) 
  pd(29,27) = pd(29,27) - rrt(250) * density(05) * density(29) 
  pd(29,29) = pd(29,29) - rrt(250) * density(05) * density(27) 
  pd(04,02) = pd(04,02) + rrt(251) * density(27) * density(29) 
  pd(04,27) = pd(04,27) + rrt(251) * density(02) * density(29) 
  pd(04,29) = pd(04,29) + rrt(251) * density(02) * density(27) 
  pd(05,02) = pd(05,02) + rrt(251) * density(27) * density(29) 
  pd(05,27) = pd(05,27) + rrt(251) * density(02) * density(29) 
  pd(05,29) = pd(05,29) + rrt(251) * density(02) * density(27) 
  pd(27,02) = pd(27,02) - rrt(251) * density(27) * density(29) 
  pd(27,27) = pd(27,27) - rrt(251) * density(02) * density(29) 
  pd(27,29) = pd(27,29) - rrt(251) * density(02) * density(27) 
  pd(29,02) = pd(29,02) - rrt(251) * density(27) * density(29) 
  pd(29,27) = pd(29,27) - rrt(251) * density(02) * density(29) 
  pd(29,29) = pd(29,29) - rrt(251) * density(02) * density(27) 
  pd(04,04) = pd(04,04) + rrt(252) * density(27) * density(29) 
  pd(04,27) = pd(04,27) + rrt(252) * density(04) * density(29) 
  pd(04,29) = pd(04,29) + rrt(252) * density(04) * density(27) 
  pd(05,04) = pd(05,04) + rrt(252) * density(27) * density(29) 
  pd(05,27) = pd(05,27) + rrt(252) * density(04) * density(29) 
  pd(05,29) = pd(05,29) + rrt(252) * density(04) * density(27) 
  pd(27,04) = pd(27,04) - rrt(252) * density(27) * density(29) 
  pd(27,27) = pd(27,27) - rrt(252) * density(04) * density(29) 
  pd(27,29) = pd(27,29) - rrt(252) * density(04) * density(27) 
  pd(29,04) = pd(29,04) - rrt(252) * density(27) * density(29) 
  pd(29,27) = pd(29,27) - rrt(252) * density(04) * density(29) 
  pd(29,29) = pd(29,29) - rrt(252) * density(04) * density(27) 
  pd(05,03) = pd(05,03) + rrt(253) * density(27) * density(30) * 2.0d0
  pd(05,27) = pd(05,27) + rrt(253) * density(03) * density(30) * 2.0d0
  pd(05,30) = pd(05,30) + rrt(253) * density(03) * density(27) * 2.0d0
  pd(27,03) = pd(27,03) - rrt(253) * density(27) * density(30) 
  pd(27,27) = pd(27,27) - rrt(253) * density(03) * density(30) 
  pd(27,30) = pd(27,30) - rrt(253) * density(03) * density(27) 
  pd(30,03) = pd(30,03) - rrt(253) * density(27) * density(30) 
  pd(30,27) = pd(30,27) - rrt(253) * density(03) * density(30) 
  pd(30,30) = pd(30,30) - rrt(253) * density(03) * density(27) 
  pd(05,05) = pd(05,05) + rrt(254) * density(27) * density(30) * 2.0d0
  pd(05,27) = pd(05,27) + rrt(254) * density(05) * density(30) * 2.0d0
  pd(05,30) = pd(05,30) + rrt(254) * density(05) * density(27) * 2.0d0
  pd(27,05) = pd(27,05) - rrt(254) * density(27) * density(30) 
  pd(27,27) = pd(27,27) - rrt(254) * density(05) * density(30) 
  pd(27,30) = pd(27,30) - rrt(254) * density(05) * density(27) 
  pd(30,05) = pd(30,05) - rrt(254) * density(27) * density(30) 
  pd(30,27) = pd(30,27) - rrt(254) * density(05) * density(30) 
  pd(30,30) = pd(30,30) - rrt(254) * density(05) * density(27) 
  pd(05,02) = pd(05,02) + rrt(255) * density(27) * density(30) * 2.0d0
  pd(05,27) = pd(05,27) + rrt(255) * density(02) * density(30) * 2.0d0
  pd(05,30) = pd(05,30) + rrt(255) * density(02) * density(27) * 2.0d0
  pd(27,02) = pd(27,02) - rrt(255) * density(27) * density(30) 
  pd(27,27) = pd(27,27) - rrt(255) * density(02) * density(30) 
  pd(27,30) = pd(27,30) - rrt(255) * density(02) * density(27) 
  pd(30,02) = pd(30,02) - rrt(255) * density(27) * density(30) 
  pd(30,27) = pd(30,27) - rrt(255) * density(02) * density(30) 
  pd(30,30) = pd(30,30) - rrt(255) * density(02) * density(27) 
  pd(05,04) = pd(05,04) + rrt(256) * density(27) * density(30) * 2.0d0
  pd(05,27) = pd(05,27) + rrt(256) * density(04) * density(30) * 2.0d0
  pd(05,30) = pd(05,30) + rrt(256) * density(04) * density(27) * 2.0d0
  pd(27,04) = pd(27,04) - rrt(256) * density(27) * density(30) 
  pd(27,27) = pd(27,27) - rrt(256) * density(04) * density(30) 
  pd(27,30) = pd(27,30) - rrt(256) * density(04) * density(27) 
  pd(30,04) = pd(30,04) - rrt(256) * density(27) * density(30) 
  pd(30,27) = pd(30,27) - rrt(256) * density(04) * density(30) 
  pd(30,30) = pd(30,30) - rrt(256) * density(04) * density(27) 
  pd(03,03) = pd(03,03) + rrt(257) * density(27) * density(32) 
  pd(03,27) = pd(03,27) + rrt(257) * density(03) * density(32) 
  pd(03,32) = pd(03,32) + rrt(257) * density(03) * density(27) 
  pd(04,03) = pd(04,03) + rrt(257) * density(27) * density(32) 
  pd(04,27) = pd(04,27) + rrt(257) * density(03) * density(32) 
  pd(04,32) = pd(04,32) + rrt(257) * density(03) * density(27) 
  pd(27,03) = pd(27,03) - rrt(257) * density(27) * density(32) 
  pd(27,27) = pd(27,27) - rrt(257) * density(03) * density(32) 
  pd(27,32) = pd(27,32) - rrt(257) * density(03) * density(27) 
  pd(32,03) = pd(32,03) - rrt(257) * density(27) * density(32) 
  pd(32,27) = pd(32,27) - rrt(257) * density(03) * density(32) 
  pd(32,32) = pd(32,32) - rrt(257) * density(03) * density(27) 
  pd(03,05) = pd(03,05) + rrt(258) * density(27) * density(32) 
  pd(03,27) = pd(03,27) + rrt(258) * density(05) * density(32) 
  pd(03,32) = pd(03,32) + rrt(258) * density(05) * density(27) 
  pd(04,05) = pd(04,05) + rrt(258) * density(27) * density(32) 
  pd(04,27) = pd(04,27) + rrt(258) * density(05) * density(32) 
  pd(04,32) = pd(04,32) + rrt(258) * density(05) * density(27) 
  pd(27,05) = pd(27,05) - rrt(258) * density(27) * density(32) 
  pd(27,27) = pd(27,27) - rrt(258) * density(05) * density(32) 
  pd(27,32) = pd(27,32) - rrt(258) * density(05) * density(27) 
  pd(32,05) = pd(32,05) - rrt(258) * density(27) * density(32) 
  pd(32,27) = pd(32,27) - rrt(258) * density(05) * density(32) 
  pd(32,32) = pd(32,32) - rrt(258) * density(05) * density(27) 
  pd(03,02) = pd(03,02) + rrt(259) * density(27) * density(32) 
  pd(03,27) = pd(03,27) + rrt(259) * density(02) * density(32) 
  pd(03,32) = pd(03,32) + rrt(259) * density(02) * density(27) 
  pd(04,02) = pd(04,02) + rrt(259) * density(27) * density(32) 
  pd(04,27) = pd(04,27) + rrt(259) * density(02) * density(32) 
  pd(04,32) = pd(04,32) + rrt(259) * density(02) * density(27) 
  pd(27,02) = pd(27,02) - rrt(259) * density(27) * density(32) 
  pd(27,27) = pd(27,27) - rrt(259) * density(02) * density(32) 
  pd(27,32) = pd(27,32) - rrt(259) * density(02) * density(27) 
  pd(32,02) = pd(32,02) - rrt(259) * density(27) * density(32) 
  pd(32,27) = pd(32,27) - rrt(259) * density(02) * density(32) 
  pd(32,32) = pd(32,32) - rrt(259) * density(02) * density(27) 
  pd(03,04) = pd(03,04) + rrt(260) * density(27) * density(32) 
  pd(03,27) = pd(03,27) + rrt(260) * density(04) * density(32) 
  pd(03,32) = pd(03,32) + rrt(260) * density(04) * density(27) 
  pd(04,04) = pd(04,04) + rrt(260) * density(27) * density(32) 
  pd(04,27) = pd(04,27) + rrt(260) * density(04) * density(32) 
  pd(04,32) = pd(04,32) + rrt(260) * density(04) * density(27) 
  pd(27,04) = pd(27,04) - rrt(260) * density(27) * density(32) 
  pd(27,27) = pd(27,27) - rrt(260) * density(04) * density(32) 
  pd(27,32) = pd(27,32) - rrt(260) * density(04) * density(27) 
  pd(32,04) = pd(32,04) - rrt(260) * density(27) * density(32) 
  pd(32,27) = pd(32,27) - rrt(260) * density(04) * density(32) 
  pd(32,32) = pd(32,32) - rrt(260) * density(04) * density(27) 
  pd(03,03) = pd(03,03) + rrt(261) * density(27) * density(34) * 2.0d0
  pd(03,27) = pd(03,27) + rrt(261) * density(03) * density(34) * 2.0d0
  pd(03,34) = pd(03,34) + rrt(261) * density(03) * density(27) * 2.0d0
  pd(04,03) = pd(04,03) + rrt(261) * density(27) * density(34) 
  pd(04,27) = pd(04,27) + rrt(261) * density(03) * density(34) 
  pd(04,34) = pd(04,34) + rrt(261) * density(03) * density(27) 
  pd(27,03) = pd(27,03) - rrt(261) * density(27) * density(34) 
  pd(27,27) = pd(27,27) - rrt(261) * density(03) * density(34) 
  pd(27,34) = pd(27,34) - rrt(261) * density(03) * density(27) 
  pd(34,03) = pd(34,03) - rrt(261) * density(27) * density(34) 
  pd(34,27) = pd(34,27) - rrt(261) * density(03) * density(34) 
  pd(34,34) = pd(34,34) - rrt(261) * density(03) * density(27) 
  pd(03,05) = pd(03,05) + rrt(262) * density(27) * density(34) * 2.0d0
  pd(03,27) = pd(03,27) + rrt(262) * density(05) * density(34) * 2.0d0
  pd(03,34) = pd(03,34) + rrt(262) * density(05) * density(27) * 2.0d0
  pd(04,05) = pd(04,05) + rrt(262) * density(27) * density(34) 
  pd(04,27) = pd(04,27) + rrt(262) * density(05) * density(34) 
  pd(04,34) = pd(04,34) + rrt(262) * density(05) * density(27) 
  pd(27,05) = pd(27,05) - rrt(262) * density(27) * density(34) 
  pd(27,27) = pd(27,27) - rrt(262) * density(05) * density(34) 
  pd(27,34) = pd(27,34) - rrt(262) * density(05) * density(27) 
  pd(34,05) = pd(34,05) - rrt(262) * density(27) * density(34) 
  pd(34,27) = pd(34,27) - rrt(262) * density(05) * density(34) 
  pd(34,34) = pd(34,34) - rrt(262) * density(05) * density(27) 
  pd(03,02) = pd(03,02) + rrt(263) * density(27) * density(34) * 2.0d0
  pd(03,27) = pd(03,27) + rrt(263) * density(02) * density(34) * 2.0d0
  pd(03,34) = pd(03,34) + rrt(263) * density(02) * density(27) * 2.0d0
  pd(04,02) = pd(04,02) + rrt(263) * density(27) * density(34) 
  pd(04,27) = pd(04,27) + rrt(263) * density(02) * density(34) 
  pd(04,34) = pd(04,34) + rrt(263) * density(02) * density(27) 
  pd(27,02) = pd(27,02) - rrt(263) * density(27) * density(34) 
  pd(27,27) = pd(27,27) - rrt(263) * density(02) * density(34) 
  pd(27,34) = pd(27,34) - rrt(263) * density(02) * density(27) 
  pd(34,02) = pd(34,02) - rrt(263) * density(27) * density(34) 
  pd(34,27) = pd(34,27) - rrt(263) * density(02) * density(34) 
  pd(34,34) = pd(34,34) - rrt(263) * density(02) * density(27) 
  pd(03,04) = pd(03,04) + rrt(264) * density(27) * density(34) * 2.0d0
  pd(03,27) = pd(03,27) + rrt(264) * density(04) * density(34) * 2.0d0
  pd(03,34) = pd(03,34) + rrt(264) * density(04) * density(27) * 2.0d0
  pd(04,04) = pd(04,04) + rrt(264) * density(27) * density(34) 
  pd(04,27) = pd(04,27) + rrt(264) * density(04) * density(34) 
  pd(04,34) = pd(04,34) + rrt(264) * density(04) * density(27) 
  pd(27,04) = pd(27,04) - rrt(264) * density(27) * density(34) 
  pd(27,27) = pd(27,27) - rrt(264) * density(04) * density(34) 
  pd(27,34) = pd(27,34) - rrt(264) * density(04) * density(27) 
  pd(34,04) = pd(34,04) - rrt(264) * density(27) * density(34) 
  pd(34,27) = pd(34,27) - rrt(264) * density(04) * density(34) 
  pd(34,34) = pd(34,34) - rrt(264) * density(04) * density(27) 
  pd(03,03) = pd(03,03) + rrt(265) * density(27) * density(39) 
  pd(03,27) = pd(03,27) + rrt(265) * density(03) * density(39) 
  pd(03,39) = pd(03,39) + rrt(265) * density(03) * density(27) 
  pd(05,03) = pd(05,03) + rrt(265) * density(27) * density(39) 
  pd(05,27) = pd(05,27) + rrt(265) * density(03) * density(39) 
  pd(05,39) = pd(05,39) + rrt(265) * density(03) * density(27) 
  pd(27,03) = pd(27,03) - rrt(265) * density(27) * density(39) 
  pd(27,27) = pd(27,27) - rrt(265) * density(03) * density(39) 
  pd(27,39) = pd(27,39) - rrt(265) * density(03) * density(27) 
  pd(39,03) = pd(39,03) - rrt(265) * density(27) * density(39) 
  pd(39,27) = pd(39,27) - rrt(265) * density(03) * density(39) 
  pd(39,39) = pd(39,39) - rrt(265) * density(03) * density(27) 
  pd(03,05) = pd(03,05) + rrt(266) * density(27) * density(39) 
  pd(03,27) = pd(03,27) + rrt(266) * density(05) * density(39) 
  pd(03,39) = pd(03,39) + rrt(266) * density(05) * density(27) 
  pd(05,05) = pd(05,05) + rrt(266) * density(27) * density(39) 
  pd(05,27) = pd(05,27) + rrt(266) * density(05) * density(39) 
  pd(05,39) = pd(05,39) + rrt(266) * density(05) * density(27) 
  pd(27,05) = pd(27,05) - rrt(266) * density(27) * density(39) 
  pd(27,27) = pd(27,27) - rrt(266) * density(05) * density(39) 
  pd(27,39) = pd(27,39) - rrt(266) * density(05) * density(27) 
  pd(39,05) = pd(39,05) - rrt(266) * density(27) * density(39) 
  pd(39,27) = pd(39,27) - rrt(266) * density(05) * density(39) 
  pd(39,39) = pd(39,39) - rrt(266) * density(05) * density(27) 
  pd(03,02) = pd(03,02) + rrt(267) * density(27) * density(39) 
  pd(03,27) = pd(03,27) + rrt(267) * density(02) * density(39) 
  pd(03,39) = pd(03,39) + rrt(267) * density(02) * density(27) 
  pd(05,02) = pd(05,02) + rrt(267) * density(27) * density(39) 
  pd(05,27) = pd(05,27) + rrt(267) * density(02) * density(39) 
  pd(05,39) = pd(05,39) + rrt(267) * density(02) * density(27) 
  pd(27,02) = pd(27,02) - rrt(267) * density(27) * density(39) 
  pd(27,27) = pd(27,27) - rrt(267) * density(02) * density(39) 
  pd(27,39) = pd(27,39) - rrt(267) * density(02) * density(27) 
  pd(39,02) = pd(39,02) - rrt(267) * density(27) * density(39) 
  pd(39,27) = pd(39,27) - rrt(267) * density(02) * density(39) 
  pd(39,39) = pd(39,39) - rrt(267) * density(02) * density(27) 
  pd(03,04) = pd(03,04) + rrt(268) * density(27) * density(39) 
  pd(03,27) = pd(03,27) + rrt(268) * density(04) * density(39) 
  pd(03,39) = pd(03,39) + rrt(268) * density(04) * density(27) 
  pd(05,04) = pd(05,04) + rrt(268) * density(27) * density(39) 
  pd(05,27) = pd(05,27) + rrt(268) * density(04) * density(39) 
  pd(05,39) = pd(05,39) + rrt(268) * density(04) * density(27) 
  pd(27,04) = pd(27,04) - rrt(268) * density(27) * density(39) 
  pd(27,27) = pd(27,27) - rrt(268) * density(04) * density(39) 
  pd(27,39) = pd(27,39) - rrt(268) * density(04) * density(27) 
  pd(39,04) = pd(39,04) - rrt(268) * density(27) * density(39) 
  pd(39,27) = pd(39,27) - rrt(268) * density(04) * density(39) 
  pd(39,39) = pd(39,39) - rrt(268) * density(04) * density(27) 
  pd(03,02) = pd(03,02) + rrt(269) * density(15) 
  pd(03,15) = pd(03,15) + rrt(269) * density(02) 
  pd(15,02) = pd(15,02) - rrt(269) * density(15) 
  pd(15,15) = pd(15,15) - rrt(269) * density(02) 
  pd(15,02) = pd(15,02) + rrt(270) * density(16) 
  pd(15,16) = pd(15,16) + rrt(270) * density(02) 
  pd(16,02) = pd(16,02) - rrt(270) * density(16) 
  pd(16,16) = pd(16,16) - rrt(270) * density(02) 
  pd(16,02) = pd(16,02) + rrt(271) * density(17) 
  pd(16,17) = pd(16,17) + rrt(271) * density(02) 
  pd(17,02) = pd(17,02) - rrt(271) * density(17) 
  pd(17,17) = pd(17,17) - rrt(271) * density(02) 
  pd(17,02) = pd(17,02) + rrt(272) * density(18) 
  pd(17,18) = pd(17,18) + rrt(272) * density(02) 
  pd(18,02) = pd(18,02) - rrt(272) * density(18) 
  pd(18,18) = pd(18,18) - rrt(272) * density(02) 
  pd(18,02) = pd(18,02) + rrt(273) * density(19) 
  pd(18,19) = pd(18,19) + rrt(273) * density(02) 
  pd(19,02) = pd(19,02) - rrt(273) * density(19) 
  pd(19,19) = pd(19,19) - rrt(273) * density(02) 
  pd(19,02) = pd(19,02) + rrt(274) * density(20) 
  pd(19,20) = pd(19,20) + rrt(274) * density(02) 
  pd(20,02) = pd(20,02) - rrt(274) * density(20) 
  pd(20,20) = pd(20,20) - rrt(274) * density(02) 
  pd(20,02) = pd(20,02) + rrt(275) * density(21) 
  pd(20,21) = pd(20,21) + rrt(275) * density(02) 
  pd(21,02) = pd(21,02) - rrt(275) * density(21) 
  pd(21,21) = pd(21,21) - rrt(275) * density(02) 
  pd(21,02) = pd(21,02) + rrt(276) * density(22) 
  pd(21,22) = pd(21,22) + rrt(276) * density(02) 
  pd(22,02) = pd(22,02) - rrt(276) * density(22) 
  pd(22,22) = pd(22,22) - rrt(276) * density(02) 
  pd(03,03) = pd(03,03) + rrt(277) * density(15) 
  pd(03,15) = pd(03,15) + rrt(277) * density(03) 
  pd(15,03) = pd(15,03) - rrt(277) * density(15) 
  pd(15,15) = pd(15,15) - rrt(277) * density(03) 
  pd(15,03) = pd(15,03) + rrt(278) * density(16) 
  pd(15,16) = pd(15,16) + rrt(278) * density(03) 
  pd(16,03) = pd(16,03) - rrt(278) * density(16) 
  pd(16,16) = pd(16,16) - rrt(278) * density(03) 
  pd(16,03) = pd(16,03) + rrt(279) * density(17) 
  pd(16,17) = pd(16,17) + rrt(279) * density(03) 
  pd(17,03) = pd(17,03) - rrt(279) * density(17) 
  pd(17,17) = pd(17,17) - rrt(279) * density(03) 
  pd(17,03) = pd(17,03) + rrt(280) * density(18) 
  pd(17,18) = pd(17,18) + rrt(280) * density(03) 
  pd(18,03) = pd(18,03) - rrt(280) * density(18) 
  pd(18,18) = pd(18,18) - rrt(280) * density(03) 
  pd(18,03) = pd(18,03) + rrt(281) * density(19) 
  pd(18,19) = pd(18,19) + rrt(281) * density(03) 
  pd(19,03) = pd(19,03) - rrt(281) * density(19) 
  pd(19,19) = pd(19,19) - rrt(281) * density(03) 
  pd(19,03) = pd(19,03) + rrt(282) * density(20) 
  pd(19,20) = pd(19,20) + rrt(282) * density(03) 
  pd(20,03) = pd(20,03) - rrt(282) * density(20) 
  pd(20,20) = pd(20,20) - rrt(282) * density(03) 
  pd(20,03) = pd(20,03) + rrt(283) * density(21) 
  pd(20,21) = pd(20,21) + rrt(283) * density(03) 
  pd(21,03) = pd(21,03) - rrt(283) * density(21) 
  pd(21,21) = pd(21,21) - rrt(283) * density(03) 
  pd(21,03) = pd(21,03) + rrt(284) * density(22) 
  pd(21,22) = pd(21,22) + rrt(284) * density(03) 
  pd(22,03) = pd(22,03) - rrt(284) * density(22) 
  pd(22,22) = pd(22,22) - rrt(284) * density(03) 
  pd(03,05) = pd(03,05) + rrt(285) * density(15) 
  pd(03,15) = pd(03,15) + rrt(285) * density(05) 
  pd(15,05) = pd(15,05) - rrt(285) * density(15) 
  pd(15,15) = pd(15,15) - rrt(285) * density(05) 
  pd(15,05) = pd(15,05) + rrt(286) * density(16) 
  pd(15,16) = pd(15,16) + rrt(286) * density(05) 
  pd(16,05) = pd(16,05) - rrt(286) * density(16) 
  pd(16,16) = pd(16,16) - rrt(286) * density(05) 
  pd(16,05) = pd(16,05) + rrt(287) * density(17) 
  pd(16,17) = pd(16,17) + rrt(287) * density(05) 
  pd(17,05) = pd(17,05) - rrt(287) * density(17) 
  pd(17,17) = pd(17,17) - rrt(287) * density(05) 
  pd(17,05) = pd(17,05) + rrt(288) * density(18) 
  pd(17,18) = pd(17,18) + rrt(288) * density(05) 
  pd(18,05) = pd(18,05) - rrt(288) * density(18) 
  pd(18,18) = pd(18,18) - rrt(288) * density(05) 
  pd(18,05) = pd(18,05) + rrt(289) * density(19) 
  pd(18,19) = pd(18,19) + rrt(289) * density(05) 
  pd(19,05) = pd(19,05) - rrt(289) * density(19) 
  pd(19,19) = pd(19,19) - rrt(289) * density(05) 
  pd(19,05) = pd(19,05) + rrt(290) * density(20) 
  pd(19,20) = pd(19,20) + rrt(290) * density(05) 
  pd(20,05) = pd(20,05) - rrt(290) * density(20) 
  pd(20,20) = pd(20,20) - rrt(290) * density(05) 
  pd(20,05) = pd(20,05) + rrt(291) * density(21) 
  pd(20,21) = pd(20,21) + rrt(291) * density(05) 
  pd(21,05) = pd(21,05) - rrt(291) * density(21) 
  pd(21,21) = pd(21,21) - rrt(291) * density(05) 
  pd(21,05) = pd(21,05) + rrt(292) * density(22) 
  pd(21,22) = pd(21,22) + rrt(292) * density(05) 
  pd(22,05) = pd(22,05) - rrt(292) * density(22) 
  pd(22,22) = pd(22,22) - rrt(292) * density(05) 
  pd(03,04) = pd(03,04) + rrt(293) * density(15) 
  pd(03,15) = pd(03,15) + rrt(293) * density(04) 
  pd(15,04) = pd(15,04) - rrt(293) * density(15) 
  pd(15,15) = pd(15,15) - rrt(293) * density(04) 
  pd(15,04) = pd(15,04) + rrt(294) * density(16) 
  pd(15,16) = pd(15,16) + rrt(294) * density(04) 
  pd(16,04) = pd(16,04) - rrt(294) * density(16) 
  pd(16,16) = pd(16,16) - rrt(294) * density(04) 
  pd(16,04) = pd(16,04) + rrt(295) * density(17) 
  pd(16,17) = pd(16,17) + rrt(295) * density(04) 
  pd(17,04) = pd(17,04) - rrt(295) * density(17) 
  pd(17,17) = pd(17,17) - rrt(295) * density(04) 
  pd(17,04) = pd(17,04) + rrt(296) * density(18) 
  pd(17,18) = pd(17,18) + rrt(296) * density(04) 
  pd(18,04) = pd(18,04) - rrt(296) * density(18) 
  pd(18,18) = pd(18,18) - rrt(296) * density(04) 
  pd(18,04) = pd(18,04) + rrt(297) * density(19) 
  pd(18,19) = pd(18,19) + rrt(297) * density(04) 
  pd(19,04) = pd(19,04) - rrt(297) * density(19) 
  pd(19,19) = pd(19,19) - rrt(297) * density(04) 
  pd(19,04) = pd(19,04) + rrt(298) * density(20) 
  pd(19,20) = pd(19,20) + rrt(298) * density(04) 
  pd(20,04) = pd(20,04) - rrt(298) * density(20) 
  pd(20,20) = pd(20,20) - rrt(298) * density(04) 
  pd(20,04) = pd(20,04) + rrt(299) * density(21) 
  pd(20,21) = pd(20,21) + rrt(299) * density(04) 
  pd(21,04) = pd(21,04) - rrt(299) * density(21) 
  pd(21,21) = pd(21,21) - rrt(299) * density(04) 
  pd(21,04) = pd(21,04) + rrt(300) * density(22) 
  pd(21,22) = pd(21,22) + rrt(300) * density(04) 
  pd(22,04) = pd(22,04) - rrt(300) * density(22) 
  pd(22,22) = pd(22,22) - rrt(300) * density(04) 
  pd(05,05) = pd(05,05) + rrt(301) * density(09) 
  pd(05,09) = pd(05,09) + rrt(301) * density(05) 
  pd(09,05) = pd(09,05) - rrt(301) * density(09) 
  pd(09,09) = pd(09,09) - rrt(301) * density(05) 
  pd(09,05) = pd(09,05) + rrt(302) * density(10) 
  pd(09,10) = pd(09,10) + rrt(302) * density(05) 
  pd(10,05) = pd(10,05) - rrt(302) * density(10) 
  pd(10,10) = pd(10,10) - rrt(302) * density(05) 
  pd(10,05) = pd(10,05) + rrt(303) * density(11) 
  pd(10,11) = pd(10,11) + rrt(303) * density(05) 
  pd(11,05) = pd(11,05) - rrt(303) * density(11) 
  pd(11,11) = pd(11,11) - rrt(303) * density(05) 
  pd(05,03) = pd(05,03) + rrt(304) * density(09) 
  pd(05,09) = pd(05,09) + rrt(304) * density(03) 
  pd(09,03) = pd(09,03) - rrt(304) * density(09) 
  pd(09,09) = pd(09,09) - rrt(304) * density(03) 
  pd(09,03) = pd(09,03) + rrt(305) * density(10) 
  pd(09,10) = pd(09,10) + rrt(305) * density(03) 
  pd(10,03) = pd(10,03) - rrt(305) * density(10) 
  pd(10,10) = pd(10,10) - rrt(305) * density(03) 
  pd(10,03) = pd(10,03) + rrt(306) * density(11) 
  pd(10,11) = pd(10,11) + rrt(306) * density(03) 
  pd(11,03) = pd(11,03) - rrt(306) * density(11) 
  pd(11,11) = pd(11,11) - rrt(306) * density(03) 
  pd(05,04) = pd(05,04) + rrt(307) * density(09) 
  pd(05,09) = pd(05,09) + rrt(307) * density(04) 
  pd(09,04) = pd(09,04) - rrt(307) * density(09) 
  pd(09,09) = pd(09,09) - rrt(307) * density(04) 
  pd(09,04) = pd(09,04) + rrt(308) * density(10) 
  pd(09,10) = pd(09,10) + rrt(308) * density(04) 
  pd(10,04) = pd(10,04) - rrt(308) * density(10) 
  pd(10,10) = pd(10,10) - rrt(308) * density(04) 
  pd(10,04) = pd(10,04) + rrt(309) * density(11) 
  pd(10,11) = pd(10,11) + rrt(309) * density(04) 
  pd(11,04) = pd(11,04) - rrt(309) * density(11) 
  pd(11,11) = pd(11,11) - rrt(309) * density(04) 
  pd(03,15) = pd(03,15) + rrt(310) * density(15) * 2.0d0
  pd(15,15) = pd(15,15) - rrt(310) * density(15) * 4.0d0
  pd(16,15) = pd(16,15) + rrt(310) * density(15) * 2.0d0
  pd(03,15) = pd(03,15) + rrt(311) * density(16) 
  pd(03,16) = pd(03,16) + rrt(311) * density(15) 
  pd(15,15) = pd(15,15) - rrt(311) * density(16) 
  pd(15,16) = pd(15,16) - rrt(311) * density(15) 
  pd(16,15) = pd(16,15) - rrt(311) * density(16) 
  pd(16,16) = pd(16,16) - rrt(311) * density(15) 
  pd(17,15) = pd(17,15) + rrt(311) * density(16) 
  pd(17,16) = pd(17,16) + rrt(311) * density(15) 
  pd(03,15) = pd(03,15) + rrt(312) * density(17) 
  pd(03,17) = pd(03,17) + rrt(312) * density(15) 
  pd(15,15) = pd(15,15) - rrt(312) * density(17) 
  pd(15,17) = pd(15,17) - rrt(312) * density(15) 
  pd(17,15) = pd(17,15) - rrt(312) * density(17) 
  pd(17,17) = pd(17,17) - rrt(312) * density(15) 
  pd(18,15) = pd(18,15) + rrt(312) * density(17) 
  pd(18,17) = pd(18,17) + rrt(312) * density(15) 
  pd(03,15) = pd(03,15) + rrt(313) * density(18) 
  pd(03,18) = pd(03,18) + rrt(313) * density(15) 
  pd(15,15) = pd(15,15) - rrt(313) * density(18) 
  pd(15,18) = pd(15,18) - rrt(313) * density(15) 
  pd(18,15) = pd(18,15) - rrt(313) * density(18) 
  pd(18,18) = pd(18,18) - rrt(313) * density(15) 
  pd(19,15) = pd(19,15) + rrt(313) * density(18) 
  pd(19,18) = pd(19,18) + rrt(313) * density(15) 
  pd(03,15) = pd(03,15) + rrt(314) * density(19) 
  pd(03,19) = pd(03,19) + rrt(314) * density(15) 
  pd(15,15) = pd(15,15) - rrt(314) * density(19) 
  pd(15,19) = pd(15,19) - rrt(314) * density(15) 
  pd(19,15) = pd(19,15) - rrt(314) * density(19) 
  pd(19,19) = pd(19,19) - rrt(314) * density(15) 
  pd(20,15) = pd(20,15) + rrt(314) * density(19) 
  pd(20,19) = pd(20,19) + rrt(314) * density(15) 
  pd(03,15) = pd(03,15) + rrt(315) * density(20) 
  pd(03,20) = pd(03,20) + rrt(315) * density(15) 
  pd(15,15) = pd(15,15) - rrt(315) * density(20) 
  pd(15,20) = pd(15,20) - rrt(315) * density(15) 
  pd(20,15) = pd(20,15) - rrt(315) * density(20) 
  pd(20,20) = pd(20,20) - rrt(315) * density(15) 
  pd(21,15) = pd(21,15) + rrt(315) * density(20) 
  pd(21,20) = pd(21,20) + rrt(315) * density(15) 
  pd(03,15) = pd(03,15) + rrt(316) * density(21) 
  pd(03,21) = pd(03,21) + rrt(316) * density(15) 
  pd(15,15) = pd(15,15) - rrt(316) * density(21) 
  pd(15,21) = pd(15,21) - rrt(316) * density(15) 
  pd(21,15) = pd(21,15) - rrt(316) * density(21) 
  pd(21,21) = pd(21,21) - rrt(316) * density(15) 
  pd(22,15) = pd(22,15) + rrt(316) * density(21) 
  pd(22,21) = pd(22,21) + rrt(316) * density(15) 
  pd(03,03) = pd(03,03) - rrt(317) * density(16) 
  pd(03,16) = pd(03,16) - rrt(317) * density(03) 
  pd(15,03) = pd(15,03) + rrt(317) * density(16) * 2.0d0
  pd(15,16) = pd(15,16) + rrt(317) * density(03) * 2.0d0
  pd(16,03) = pd(16,03) - rrt(317) * density(16) 
  pd(16,16) = pd(16,16) - rrt(317) * density(03) 
  pd(15,16) = pd(15,16) + rrt(318) * density(16) * 2.0d0
  pd(16,16) = pd(16,16) - rrt(318) * density(16) * 4.0d0
  pd(17,16) = pd(17,16) + rrt(318) * density(16) * 2.0d0
  pd(15,16) = pd(15,16) + rrt(319) * density(17) 
  pd(15,17) = pd(15,17) + rrt(319) * density(16) 
  pd(16,16) = pd(16,16) - rrt(319) * density(17) 
  pd(16,17) = pd(16,17) - rrt(319) * density(16) 
  pd(17,16) = pd(17,16) - rrt(319) * density(17) 
  pd(17,17) = pd(17,17) - rrt(319) * density(16) 
  pd(18,16) = pd(18,16) + rrt(319) * density(17) 
  pd(18,17) = pd(18,17) + rrt(319) * density(16) 
  pd(15,16) = pd(15,16) + rrt(320) * density(18) 
  pd(15,18) = pd(15,18) + rrt(320) * density(16) 
  pd(16,16) = pd(16,16) - rrt(320) * density(18) 
  pd(16,18) = pd(16,18) - rrt(320) * density(16) 
  pd(18,16) = pd(18,16) - rrt(320) * density(18) 
  pd(18,18) = pd(18,18) - rrt(320) * density(16) 
  pd(19,16) = pd(19,16) + rrt(320) * density(18) 
  pd(19,18) = pd(19,18) + rrt(320) * density(16) 
  pd(15,16) = pd(15,16) + rrt(321) * density(19) 
  pd(15,19) = pd(15,19) + rrt(321) * density(16) 
  pd(16,16) = pd(16,16) - rrt(321) * density(19) 
  pd(16,19) = pd(16,19) - rrt(321) * density(16) 
  pd(19,16) = pd(19,16) - rrt(321) * density(19) 
  pd(19,19) = pd(19,19) - rrt(321) * density(16) 
  pd(20,16) = pd(20,16) + rrt(321) * density(19) 
  pd(20,19) = pd(20,19) + rrt(321) * density(16) 
  pd(15,16) = pd(15,16) + rrt(322) * density(20) 
  pd(15,20) = pd(15,20) + rrt(322) * density(16) 
  pd(16,16) = pd(16,16) - rrt(322) * density(20) 
  pd(16,20) = pd(16,20) - rrt(322) * density(16) 
  pd(20,16) = pd(20,16) - rrt(322) * density(20) 
  pd(20,20) = pd(20,20) - rrt(322) * density(16) 
  pd(21,16) = pd(21,16) + rrt(322) * density(20) 
  pd(21,20) = pd(21,20) + rrt(322) * density(16) 
  pd(15,16) = pd(15,16) + rrt(323) * density(21) 
  pd(15,21) = pd(15,21) + rrt(323) * density(16) 
  pd(16,16) = pd(16,16) - rrt(323) * density(21) 
  pd(16,21) = pd(16,21) - rrt(323) * density(16) 
  pd(21,16) = pd(21,16) - rrt(323) * density(21) 
  pd(21,21) = pd(21,21) - rrt(323) * density(16) 
  pd(22,16) = pd(22,16) + rrt(323) * density(21) 
  pd(22,21) = pd(22,21) + rrt(323) * density(16) 
  pd(03,03) = pd(03,03) - rrt(324) * density(17) 
  pd(03,17) = pd(03,17) - rrt(324) * density(03) 
  pd(15,03) = pd(15,03) + rrt(324) * density(17) 
  pd(15,17) = pd(15,17) + rrt(324) * density(03) 
  pd(16,03) = pd(16,03) + rrt(324) * density(17) 
  pd(16,17) = pd(16,17) + rrt(324) * density(03) 
  pd(17,03) = pd(17,03) - rrt(324) * density(17) 
  pd(17,17) = pd(17,17) - rrt(324) * density(03) 
  pd(15,15) = pd(15,15) - rrt(325) * density(17) 
  pd(15,17) = pd(15,17) - rrt(325) * density(15) 
  pd(16,15) = pd(16,15) + rrt(325) * density(17) * 2.0d0
  pd(16,17) = pd(16,17) + rrt(325) * density(15) * 2.0d0
  pd(17,15) = pd(17,15) - rrt(325) * density(17) 
  pd(17,17) = pd(17,17) - rrt(325) * density(15) 
  pd(16,17) = pd(16,17) + rrt(326) * density(17) * 2.0d0
  pd(17,17) = pd(17,17) - rrt(326) * density(17) * 4.0d0
  pd(18,17) = pd(18,17) + rrt(326) * density(17) * 2.0d0
  pd(16,17) = pd(16,17) + rrt(327) * density(18) 
  pd(16,18) = pd(16,18) + rrt(327) * density(17) 
  pd(17,17) = pd(17,17) - rrt(327) * density(18) 
  pd(17,18) = pd(17,18) - rrt(327) * density(17) 
  pd(18,17) = pd(18,17) - rrt(327) * density(18) 
  pd(18,18) = pd(18,18) - rrt(327) * density(17) 
  pd(19,17) = pd(19,17) + rrt(327) * density(18) 
  pd(19,18) = pd(19,18) + rrt(327) * density(17) 
  pd(16,17) = pd(16,17) + rrt(328) * density(19) 
  pd(16,19) = pd(16,19) + rrt(328) * density(17) 
  pd(17,17) = pd(17,17) - rrt(328) * density(19) 
  pd(17,19) = pd(17,19) - rrt(328) * density(17) 
  pd(19,17) = pd(19,17) - rrt(328) * density(19) 
  pd(19,19) = pd(19,19) - rrt(328) * density(17) 
  pd(20,17) = pd(20,17) + rrt(328) * density(19) 
  pd(20,19) = pd(20,19) + rrt(328) * density(17) 
  pd(16,17) = pd(16,17) + rrt(329) * density(20) 
  pd(16,20) = pd(16,20) + rrt(329) * density(17) 
  pd(17,17) = pd(17,17) - rrt(329) * density(20) 
  pd(17,20) = pd(17,20) - rrt(329) * density(17) 
  pd(20,17) = pd(20,17) - rrt(329) * density(20) 
  pd(20,20) = pd(20,20) - rrt(329) * density(17) 
  pd(21,17) = pd(21,17) + rrt(329) * density(20) 
  pd(21,20) = pd(21,20) + rrt(329) * density(17) 
  pd(16,17) = pd(16,17) + rrt(330) * density(21) 
  pd(16,21) = pd(16,21) + rrt(330) * density(17) 
  pd(17,17) = pd(17,17) - rrt(330) * density(21) 
  pd(17,21) = pd(17,21) - rrt(330) * density(17) 
  pd(21,17) = pd(21,17) - rrt(330) * density(21) 
  pd(21,21) = pd(21,21) - rrt(330) * density(17) 
  pd(22,17) = pd(22,17) + rrt(330) * density(21) 
  pd(22,21) = pd(22,21) + rrt(330) * density(17) 
  pd(03,03) = pd(03,03) - rrt(331) * density(18) 
  pd(03,18) = pd(03,18) - rrt(331) * density(03) 
  pd(15,03) = pd(15,03) + rrt(331) * density(18) 
  pd(15,18) = pd(15,18) + rrt(331) * density(03) 
  pd(17,03) = pd(17,03) + rrt(331) * density(18) 
  pd(17,18) = pd(17,18) + rrt(331) * density(03) 
  pd(18,03) = pd(18,03) - rrt(331) * density(18) 
  pd(18,18) = pd(18,18) - rrt(331) * density(03) 
  pd(15,15) = pd(15,15) - rrt(332) * density(18) 
  pd(15,18) = pd(15,18) - rrt(332) * density(15) 
  pd(16,15) = pd(16,15) + rrt(332) * density(18) 
  pd(16,18) = pd(16,18) + rrt(332) * density(15) 
  pd(17,15) = pd(17,15) + rrt(332) * density(18) 
  pd(17,18) = pd(17,18) + rrt(332) * density(15) 
  pd(18,15) = pd(18,15) - rrt(332) * density(18) 
  pd(18,18) = pd(18,18) - rrt(332) * density(15) 
  pd(16,16) = pd(16,16) - rrt(333) * density(18) 
  pd(16,18) = pd(16,18) - rrt(333) * density(16) 
  pd(17,16) = pd(17,16) + rrt(333) * density(18) * 2.0d0
  pd(17,18) = pd(17,18) + rrt(333) * density(16) * 2.0d0
  pd(18,16) = pd(18,16) - rrt(333) * density(18) 
  pd(18,18) = pd(18,18) - rrt(333) * density(16) 
  pd(17,18) = pd(17,18) + rrt(334) * density(18) * 2.0d0
  pd(18,18) = pd(18,18) - rrt(334) * density(18) * 4.0d0
  pd(19,18) = pd(19,18) + rrt(334) * density(18) * 2.0d0
  pd(17,18) = pd(17,18) + rrt(335) * density(19) 
  pd(17,19) = pd(17,19) + rrt(335) * density(18) 
  pd(18,18) = pd(18,18) - rrt(335) * density(19) 
  pd(18,19) = pd(18,19) - rrt(335) * density(18) 
  pd(19,18) = pd(19,18) - rrt(335) * density(19) 
  pd(19,19) = pd(19,19) - rrt(335) * density(18) 
  pd(20,18) = pd(20,18) + rrt(335) * density(19) 
  pd(20,19) = pd(20,19) + rrt(335) * density(18) 
  pd(17,18) = pd(17,18) + rrt(336) * density(20) 
  pd(17,20) = pd(17,20) + rrt(336) * density(18) 
  pd(18,18) = pd(18,18) - rrt(336) * density(20) 
  pd(18,20) = pd(18,20) - rrt(336) * density(18) 
  pd(20,18) = pd(20,18) - rrt(336) * density(20) 
  pd(20,20) = pd(20,20) - rrt(336) * density(18) 
  pd(21,18) = pd(21,18) + rrt(336) * density(20) 
  pd(21,20) = pd(21,20) + rrt(336) * density(18) 
  pd(17,18) = pd(17,18) + rrt(337) * density(21) 
  pd(17,21) = pd(17,21) + rrt(337) * density(18) 
  pd(18,18) = pd(18,18) - rrt(337) * density(21) 
  pd(18,21) = pd(18,21) - rrt(337) * density(18) 
  pd(21,18) = pd(21,18) - rrt(337) * density(21) 
  pd(21,21) = pd(21,21) - rrt(337) * density(18) 
  pd(22,18) = pd(22,18) + rrt(337) * density(21) 
  pd(22,21) = pd(22,21) + rrt(337) * density(18) 
  pd(03,03) = pd(03,03) - rrt(338) * density(19) 
  pd(03,19) = pd(03,19) - rrt(338) * density(03) 
  pd(15,03) = pd(15,03) + rrt(338) * density(19) 
  pd(15,19) = pd(15,19) + rrt(338) * density(03) 
  pd(18,03) = pd(18,03) + rrt(338) * density(19) 
  pd(18,19) = pd(18,19) + rrt(338) * density(03) 
  pd(19,03) = pd(19,03) - rrt(338) * density(19) 
  pd(19,19) = pd(19,19) - rrt(338) * density(03) 
  pd(15,15) = pd(15,15) - rrt(339) * density(19) 
  pd(15,19) = pd(15,19) - rrt(339) * density(15) 
  pd(16,15) = pd(16,15) + rrt(339) * density(19) 
  pd(16,19) = pd(16,19) + rrt(339) * density(15) 
  pd(18,15) = pd(18,15) + rrt(339) * density(19) 
  pd(18,19) = pd(18,19) + rrt(339) * density(15) 
  pd(19,15) = pd(19,15) - rrt(339) * density(19) 
  pd(19,19) = pd(19,19) - rrt(339) * density(15) 
  pd(16,16) = pd(16,16) - rrt(340) * density(19) 
  pd(16,19) = pd(16,19) - rrt(340) * density(16) 
  pd(17,16) = pd(17,16) + rrt(340) * density(19) 
  pd(17,19) = pd(17,19) + rrt(340) * density(16) 
  pd(18,16) = pd(18,16) + rrt(340) * density(19) 
  pd(18,19) = pd(18,19) + rrt(340) * density(16) 
  pd(19,16) = pd(19,16) - rrt(340) * density(19) 
  pd(19,19) = pd(19,19) - rrt(340) * density(16) 
  pd(17,17) = pd(17,17) - rrt(341) * density(19) 
  pd(17,19) = pd(17,19) - rrt(341) * density(17) 
  pd(18,17) = pd(18,17) + rrt(341) * density(19) * 2.0d0
  pd(18,19) = pd(18,19) + rrt(341) * density(17) * 2.0d0
  pd(19,17) = pd(19,17) - rrt(341) * density(19) 
  pd(19,19) = pd(19,19) - rrt(341) * density(17) 
  pd(18,19) = pd(18,19) + rrt(342) * density(19) * 2.0d0
  pd(19,19) = pd(19,19) - rrt(342) * density(19) * 4.0d0
  pd(20,19) = pd(20,19) + rrt(342) * density(19) * 2.0d0
  pd(18,19) = pd(18,19) + rrt(343) * density(20) 
  pd(18,20) = pd(18,20) + rrt(343) * density(19) 
  pd(19,19) = pd(19,19) - rrt(343) * density(20) 
  pd(19,20) = pd(19,20) - rrt(343) * density(19) 
  pd(20,19) = pd(20,19) - rrt(343) * density(20) 
  pd(20,20) = pd(20,20) - rrt(343) * density(19) 
  pd(21,19) = pd(21,19) + rrt(343) * density(20) 
  pd(21,20) = pd(21,20) + rrt(343) * density(19) 
  pd(18,19) = pd(18,19) + rrt(344) * density(21) 
  pd(18,21) = pd(18,21) + rrt(344) * density(19) 
  pd(19,19) = pd(19,19) - rrt(344) * density(21) 
  pd(19,21) = pd(19,21) - rrt(344) * density(19) 
  pd(21,19) = pd(21,19) - rrt(344) * density(21) 
  pd(21,21) = pd(21,21) - rrt(344) * density(19) 
  pd(22,19) = pd(22,19) + rrt(344) * density(21) 
  pd(22,21) = pd(22,21) + rrt(344) * density(19) 
  pd(03,03) = pd(03,03) - rrt(345) * density(20) 
  pd(03,20) = pd(03,20) - rrt(345) * density(03) 
  pd(15,03) = pd(15,03) + rrt(345) * density(20) 
  pd(15,20) = pd(15,20) + rrt(345) * density(03) 
  pd(19,03) = pd(19,03) + rrt(345) * density(20) 
  pd(19,20) = pd(19,20) + rrt(345) * density(03) 
  pd(20,03) = pd(20,03) - rrt(345) * density(20) 
  pd(20,20) = pd(20,20) - rrt(345) * density(03) 
  pd(15,15) = pd(15,15) - rrt(346) * density(20) 
  pd(15,20) = pd(15,20) - rrt(346) * density(15) 
  pd(16,15) = pd(16,15) + rrt(346) * density(20) 
  pd(16,20) = pd(16,20) + rrt(346) * density(15) 
  pd(19,15) = pd(19,15) + rrt(346) * density(20) 
  pd(19,20) = pd(19,20) + rrt(346) * density(15) 
  pd(20,15) = pd(20,15) - rrt(346) * density(20) 
  pd(20,20) = pd(20,20) - rrt(346) * density(15) 
  pd(16,16) = pd(16,16) - rrt(347) * density(20) 
  pd(16,20) = pd(16,20) - rrt(347) * density(16) 
  pd(17,16) = pd(17,16) + rrt(347) * density(20) 
  pd(17,20) = pd(17,20) + rrt(347) * density(16) 
  pd(19,16) = pd(19,16) + rrt(347) * density(20) 
  pd(19,20) = pd(19,20) + rrt(347) * density(16) 
  pd(20,16) = pd(20,16) - rrt(347) * density(20) 
  pd(20,20) = pd(20,20) - rrt(347) * density(16) 
  pd(17,17) = pd(17,17) - rrt(348) * density(20) 
  pd(17,20) = pd(17,20) - rrt(348) * density(17) 
  pd(18,17) = pd(18,17) + rrt(348) * density(20) 
  pd(18,20) = pd(18,20) + rrt(348) * density(17) 
  pd(19,17) = pd(19,17) + rrt(348) * density(20) 
  pd(19,20) = pd(19,20) + rrt(348) * density(17) 
  pd(20,17) = pd(20,17) - rrt(348) * density(20) 
  pd(20,20) = pd(20,20) - rrt(348) * density(17) 
  pd(18,18) = pd(18,18) - rrt(349) * density(20) 
  pd(18,20) = pd(18,20) - rrt(349) * density(18) 
  pd(19,18) = pd(19,18) + rrt(349) * density(20) * 2.0d0
  pd(19,20) = pd(19,20) + rrt(349) * density(18) * 2.0d0
  pd(20,18) = pd(20,18) - rrt(349) * density(20) 
  pd(20,20) = pd(20,20) - rrt(349) * density(18) 
  pd(19,20) = pd(19,20) + rrt(350) * density(20) * 2.0d0
  pd(20,20) = pd(20,20) - rrt(350) * density(20) * 4.0d0
  pd(21,20) = pd(21,20) + rrt(350) * density(20) * 2.0d0
  pd(19,20) = pd(19,20) + rrt(351) * density(21) 
  pd(19,21) = pd(19,21) + rrt(351) * density(20) 
  pd(20,20) = pd(20,20) - rrt(351) * density(21) 
  pd(20,21) = pd(20,21) - rrt(351) * density(20) 
  pd(21,20) = pd(21,20) - rrt(351) * density(21) 
  pd(21,21) = pd(21,21) - rrt(351) * density(20) 
  pd(22,20) = pd(22,20) + rrt(351) * density(21) 
  pd(22,21) = pd(22,21) + rrt(351) * density(20) 
  pd(03,03) = pd(03,03) - rrt(352) * density(21) 
  pd(03,21) = pd(03,21) - rrt(352) * density(03) 
  pd(15,03) = pd(15,03) + rrt(352) * density(21) 
  pd(15,21) = pd(15,21) + rrt(352) * density(03) 
  pd(20,03) = pd(20,03) + rrt(352) * density(21) 
  pd(20,21) = pd(20,21) + rrt(352) * density(03) 
  pd(21,03) = pd(21,03) - rrt(352) * density(21) 
  pd(21,21) = pd(21,21) - rrt(352) * density(03) 
  pd(15,15) = pd(15,15) - rrt(353) * density(21) 
  pd(15,21) = pd(15,21) - rrt(353) * density(15) 
  pd(16,15) = pd(16,15) + rrt(353) * density(21) 
  pd(16,21) = pd(16,21) + rrt(353) * density(15) 
  pd(20,15) = pd(20,15) + rrt(353) * density(21) 
  pd(20,21) = pd(20,21) + rrt(353) * density(15) 
  pd(21,15) = pd(21,15) - rrt(353) * density(21) 
  pd(21,21) = pd(21,21) - rrt(353) * density(15) 
  pd(16,16) = pd(16,16) - rrt(354) * density(21) 
  pd(16,21) = pd(16,21) - rrt(354) * density(16) 
  pd(17,16) = pd(17,16) + rrt(354) * density(21) 
  pd(17,21) = pd(17,21) + rrt(354) * density(16) 
  pd(20,16) = pd(20,16) + rrt(354) * density(21) 
  pd(20,21) = pd(20,21) + rrt(354) * density(16) 
  pd(21,16) = pd(21,16) - rrt(354) * density(21) 
  pd(21,21) = pd(21,21) - rrt(354) * density(16) 
  pd(17,17) = pd(17,17) - rrt(355) * density(21) 
  pd(17,21) = pd(17,21) - rrt(355) * density(17) 
  pd(18,17) = pd(18,17) + rrt(355) * density(21) 
  pd(18,21) = pd(18,21) + rrt(355) * density(17) 
  pd(20,17) = pd(20,17) + rrt(355) * density(21) 
  pd(20,21) = pd(20,21) + rrt(355) * density(17) 
  pd(21,17) = pd(21,17) - rrt(355) * density(21) 
  pd(21,21) = pd(21,21) - rrt(355) * density(17) 
  pd(18,18) = pd(18,18) - rrt(356) * density(21) 
  pd(18,21) = pd(18,21) - rrt(356) * density(18) 
  pd(19,18) = pd(19,18) + rrt(356) * density(21) 
  pd(19,21) = pd(19,21) + rrt(356) * density(18) 
  pd(20,18) = pd(20,18) + rrt(356) * density(21) 
  pd(20,21) = pd(20,21) + rrt(356) * density(18) 
  pd(21,18) = pd(21,18) - rrt(356) * density(21) 
  pd(21,21) = pd(21,21) - rrt(356) * density(18) 
  pd(19,19) = pd(19,19) - rrt(357) * density(21) 
  pd(19,21) = pd(19,21) - rrt(357) * density(19) 
  pd(20,19) = pd(20,19) + rrt(357) * density(21) * 2.0d0
  pd(20,21) = pd(20,21) + rrt(357) * density(19) * 2.0d0
  pd(21,19) = pd(21,19) - rrt(357) * density(21) 
  pd(21,21) = pd(21,21) - rrt(357) * density(19) 
  pd(20,21) = pd(20,21) + rrt(358) * density(21) * 2.0d0
  pd(21,21) = pd(21,21) - rrt(358) * density(21) * 4.0d0
  pd(22,21) = pd(22,21) + rrt(358) * density(21) * 2.0d0
  pd(03,03) = pd(03,03) - rrt(359) * density(22) 
  pd(03,22) = pd(03,22) - rrt(359) * density(03) 
  pd(15,03) = pd(15,03) + rrt(359) * density(22) 
  pd(15,22) = pd(15,22) + rrt(359) * density(03) 
  pd(21,03) = pd(21,03) + rrt(359) * density(22) 
  pd(21,22) = pd(21,22) + rrt(359) * density(03) 
  pd(22,03) = pd(22,03) - rrt(359) * density(22) 
  pd(22,22) = pd(22,22) - rrt(359) * density(03) 
  pd(15,15) = pd(15,15) - rrt(360) * density(22) 
  pd(15,22) = pd(15,22) - rrt(360) * density(15) 
  pd(16,15) = pd(16,15) + rrt(360) * density(22) 
  pd(16,22) = pd(16,22) + rrt(360) * density(15) 
  pd(21,15) = pd(21,15) + rrt(360) * density(22) 
  pd(21,22) = pd(21,22) + rrt(360) * density(15) 
  pd(22,15) = pd(22,15) - rrt(360) * density(22) 
  pd(22,22) = pd(22,22) - rrt(360) * density(15) 
  pd(16,16) = pd(16,16) - rrt(361) * density(22) 
  pd(16,22) = pd(16,22) - rrt(361) * density(16) 
  pd(17,16) = pd(17,16) + rrt(361) * density(22) 
  pd(17,22) = pd(17,22) + rrt(361) * density(16) 
  pd(21,16) = pd(21,16) + rrt(361) * density(22) 
  pd(21,22) = pd(21,22) + rrt(361) * density(16) 
  pd(22,16) = pd(22,16) - rrt(361) * density(22) 
  pd(22,22) = pd(22,22) - rrt(361) * density(16) 
  pd(17,17) = pd(17,17) - rrt(362) * density(22) 
  pd(17,22) = pd(17,22) - rrt(362) * density(17) 
  pd(18,17) = pd(18,17) + rrt(362) * density(22) 
  pd(18,22) = pd(18,22) + rrt(362) * density(17) 
  pd(21,17) = pd(21,17) + rrt(362) * density(22) 
  pd(21,22) = pd(21,22) + rrt(362) * density(17) 
  pd(22,17) = pd(22,17) - rrt(362) * density(22) 
  pd(22,22) = pd(22,22) - rrt(362) * density(17) 
  pd(18,18) = pd(18,18) - rrt(363) * density(22) 
  pd(18,22) = pd(18,22) - rrt(363) * density(18) 
  pd(19,18) = pd(19,18) + rrt(363) * density(22) 
  pd(19,22) = pd(19,22) + rrt(363) * density(18) 
  pd(21,18) = pd(21,18) + rrt(363) * density(22) 
  pd(21,22) = pd(21,22) + rrt(363) * density(18) 
  pd(22,18) = pd(22,18) - rrt(363) * density(22) 
  pd(22,22) = pd(22,22) - rrt(363) * density(18) 
  pd(19,19) = pd(19,19) - rrt(364) * density(22) 
  pd(19,22) = pd(19,22) - rrt(364) * density(19) 
  pd(20,19) = pd(20,19) + rrt(364) * density(22) 
  pd(20,22) = pd(20,22) + rrt(364) * density(19) 
  pd(21,19) = pd(21,19) + rrt(364) * density(22) 
  pd(21,22) = pd(21,22) + rrt(364) * density(19) 
  pd(22,19) = pd(22,19) - rrt(364) * density(22) 
  pd(22,22) = pd(22,22) - rrt(364) * density(19) 
  pd(20,20) = pd(20,20) - rrt(365) * density(22) 
  pd(20,22) = pd(20,22) - rrt(365) * density(20) 
  pd(21,20) = pd(21,20) + rrt(365) * density(22) * 2.0d0
  pd(21,22) = pd(21,22) + rrt(365) * density(20) * 2.0d0
  pd(22,20) = pd(22,20) - rrt(365) * density(22) 
  pd(22,22) = pd(22,22) - rrt(365) * density(20) 
  pd(05,09) = pd(05,09) + rrt(366) * density(09) * 2.0d0
  pd(09,09) = pd(09,09) - rrt(366) * density(09) * 4.0d0
  pd(10,09) = pd(10,09) + rrt(366) * density(09) * 2.0d0
  pd(05,09) = pd(05,09) + rrt(367) * density(10) 
  pd(05,10) = pd(05,10) + rrt(367) * density(09) 
  pd(09,09) = pd(09,09) - rrt(367) * density(10) 
  pd(09,10) = pd(09,10) - rrt(367) * density(09) 
  pd(10,09) = pd(10,09) - rrt(367) * density(10) 
  pd(10,10) = pd(10,10) - rrt(367) * density(09) 
  pd(11,09) = pd(11,09) + rrt(367) * density(10) 
  pd(11,10) = pd(11,10) + rrt(367) * density(09) 
  pd(05,05) = pd(05,05) - rrt(368) * density(10) 
  pd(05,10) = pd(05,10) - rrt(368) * density(05) 
  pd(09,05) = pd(09,05) + rrt(368) * density(10) * 2.0d0
  pd(09,10) = pd(09,10) + rrt(368) * density(05) * 2.0d0
  pd(10,05) = pd(10,05) - rrt(368) * density(10) 
  pd(10,10) = pd(10,10) - rrt(368) * density(05) 
  pd(09,10) = pd(09,10) + rrt(369) * density(10) * 2.0d0
  pd(10,10) = pd(10,10) - rrt(369) * density(10) * 4.0d0
  pd(11,10) = pd(11,10) + rrt(369) * density(10) * 2.0d0
  pd(05,05) = pd(05,05) - rrt(370) * density(11) 
  pd(05,11) = pd(05,11) - rrt(370) * density(05) 
  pd(09,05) = pd(09,05) + rrt(370) * density(11) 
  pd(09,11) = pd(09,11) + rrt(370) * density(05) 
  pd(10,05) = pd(10,05) + rrt(370) * density(11) 
  pd(10,11) = pd(10,11) + rrt(370) * density(05) 
  pd(11,05) = pd(11,05) - rrt(370) * density(11) 
  pd(11,11) = pd(11,11) - rrt(370) * density(05) 
  pd(09,09) = pd(09,09) - rrt(371) * density(11) 
  pd(09,11) = pd(09,11) - rrt(371) * density(09) 
  pd(10,09) = pd(10,09) + rrt(371) * density(11) * 2.0d0
  pd(10,11) = pd(10,11) + rrt(371) * density(09) * 2.0d0
  pd(11,09) = pd(11,09) - rrt(371) * density(11) 
  pd(11,11) = pd(11,11) - rrt(371) * density(09) 
  pd(03,03) = pd(03,03) - rrt(372) * density(09) 
  pd(03,09) = pd(03,09) - rrt(372) * density(03) 
  pd(05,03) = pd(05,03) + rrt(372) * density(09) 
  pd(05,09) = pd(05,09) + rrt(372) * density(03) 
  pd(09,03) = pd(09,03) - rrt(372) * density(09) 
  pd(09,09) = pd(09,09) - rrt(372) * density(03) 
  pd(15,03) = pd(15,03) + rrt(372) * density(09) 
  pd(15,09) = pd(15,09) + rrt(372) * density(03) 
  pd(05,09) = pd(05,09) + rrt(373) * density(15) 
  pd(05,15) = pd(05,15) + rrt(373) * density(09) 
  pd(09,09) = pd(09,09) - rrt(373) * density(15) 
  pd(09,15) = pd(09,15) - rrt(373) * density(09) 
  pd(15,09) = pd(15,09) - rrt(373) * density(15) 
  pd(15,15) = pd(15,15) - rrt(373) * density(09) 
  pd(16,09) = pd(16,09) + rrt(373) * density(15) 
  pd(16,15) = pd(16,15) + rrt(373) * density(09) 
  pd(05,09) = pd(05,09) + rrt(374) * density(16) 
  pd(05,16) = pd(05,16) + rrt(374) * density(09) 
  pd(09,09) = pd(09,09) - rrt(374) * density(16) 
  pd(09,16) = pd(09,16) - rrt(374) * density(09) 
  pd(16,09) = pd(16,09) - rrt(374) * density(16) 
  pd(16,16) = pd(16,16) - rrt(374) * density(09) 
  pd(17,09) = pd(17,09) + rrt(374) * density(16) 
  pd(17,16) = pd(17,16) + rrt(374) * density(09) 
  pd(05,09) = pd(05,09) + rrt(375) * density(17) 
  pd(05,17) = pd(05,17) + rrt(375) * density(09) 
  pd(09,09) = pd(09,09) - rrt(375) * density(17) 
  pd(09,17) = pd(09,17) - rrt(375) * density(09) 
  pd(17,09) = pd(17,09) - rrt(375) * density(17) 
  pd(17,17) = pd(17,17) - rrt(375) * density(09) 
  pd(18,09) = pd(18,09) + rrt(375) * density(17) 
  pd(18,17) = pd(18,17) + rrt(375) * density(09) 
  pd(05,09) = pd(05,09) + rrt(376) * density(18) 
  pd(05,18) = pd(05,18) + rrt(376) * density(09) 
  pd(09,09) = pd(09,09) - rrt(376) * density(18) 
  pd(09,18) = pd(09,18) - rrt(376) * density(09) 
  pd(18,09) = pd(18,09) - rrt(376) * density(18) 
  pd(18,18) = pd(18,18) - rrt(376) * density(09) 
  pd(19,09) = pd(19,09) + rrt(376) * density(18) 
  pd(19,18) = pd(19,18) + rrt(376) * density(09) 
  pd(05,09) = pd(05,09) + rrt(377) * density(19) 
  pd(05,19) = pd(05,19) + rrt(377) * density(09) 
  pd(09,09) = pd(09,09) - rrt(377) * density(19) 
  pd(09,19) = pd(09,19) - rrt(377) * density(09) 
  pd(19,09) = pd(19,09) - rrt(377) * density(19) 
  pd(19,19) = pd(19,19) - rrt(377) * density(09) 
  pd(20,09) = pd(20,09) + rrt(377) * density(19) 
  pd(20,19) = pd(20,19) + rrt(377) * density(09) 
  pd(05,09) = pd(05,09) + rrt(378) * density(20) 
  pd(05,20) = pd(05,20) + rrt(378) * density(09) 
  pd(09,09) = pd(09,09) - rrt(378) * density(20) 
  pd(09,20) = pd(09,20) - rrt(378) * density(09) 
  pd(20,09) = pd(20,09) - rrt(378) * density(20) 
  pd(20,20) = pd(20,20) - rrt(378) * density(09) 
  pd(21,09) = pd(21,09) + rrt(378) * density(20) 
  pd(21,20) = pd(21,20) + rrt(378) * density(09) 
  pd(05,09) = pd(05,09) + rrt(379) * density(21) 
  pd(05,21) = pd(05,21) + rrt(379) * density(09) 
  pd(09,09) = pd(09,09) - rrt(379) * density(21) 
  pd(09,21) = pd(09,21) - rrt(379) * density(09) 
  pd(21,09) = pd(21,09) - rrt(379) * density(21) 
  pd(21,21) = pd(21,21) - rrt(379) * density(09) 
  pd(22,09) = pd(22,09) + rrt(379) * density(21) 
  pd(22,21) = pd(22,21) + rrt(379) * density(09) 
  pd(03,03) = pd(03,03) - rrt(380) * density(10) 
  pd(03,10) = pd(03,10) - rrt(380) * density(03) 
  pd(09,03) = pd(09,03) + rrt(380) * density(10) 
  pd(09,10) = pd(09,10) + rrt(380) * density(03) 
  pd(10,03) = pd(10,03) - rrt(380) * density(10) 
  pd(10,10) = pd(10,10) - rrt(380) * density(03) 
  pd(15,03) = pd(15,03) + rrt(380) * density(10) 
  pd(15,10) = pd(15,10) + rrt(380) * density(03) 
  pd(09,10) = pd(09,10) + rrt(381) * density(15) 
  pd(09,15) = pd(09,15) + rrt(381) * density(10) 
  pd(10,10) = pd(10,10) - rrt(381) * density(15) 
  pd(10,15) = pd(10,15) - rrt(381) * density(10) 
  pd(15,10) = pd(15,10) - rrt(381) * density(15) 
  pd(15,15) = pd(15,15) - rrt(381) * density(10) 
  pd(16,10) = pd(16,10) + rrt(381) * density(15) 
  pd(16,15) = pd(16,15) + rrt(381) * density(10) 
  pd(09,10) = pd(09,10) + rrt(382) * density(16) 
  pd(09,16) = pd(09,16) + rrt(382) * density(10) 
  pd(10,10) = pd(10,10) - rrt(382) * density(16) 
  pd(10,16) = pd(10,16) - rrt(382) * density(10) 
  pd(16,10) = pd(16,10) - rrt(382) * density(16) 
  pd(16,16) = pd(16,16) - rrt(382) * density(10) 
  pd(17,10) = pd(17,10) + rrt(382) * density(16) 
  pd(17,16) = pd(17,16) + rrt(382) * density(10) 
  pd(09,10) = pd(09,10) + rrt(383) * density(17) 
  pd(09,17) = pd(09,17) + rrt(383) * density(10) 
  pd(10,10) = pd(10,10) - rrt(383) * density(17) 
  pd(10,17) = pd(10,17) - rrt(383) * density(10) 
  pd(17,10) = pd(17,10) - rrt(383) * density(17) 
  pd(17,17) = pd(17,17) - rrt(383) * density(10) 
  pd(18,10) = pd(18,10) + rrt(383) * density(17) 
  pd(18,17) = pd(18,17) + rrt(383) * density(10) 
  pd(09,10) = pd(09,10) + rrt(384) * density(18) 
  pd(09,18) = pd(09,18) + rrt(384) * density(10) 
  pd(10,10) = pd(10,10) - rrt(384) * density(18) 
  pd(10,18) = pd(10,18) - rrt(384) * density(10) 
  pd(18,10) = pd(18,10) - rrt(384) * density(18) 
  pd(18,18) = pd(18,18) - rrt(384) * density(10) 
  pd(19,10) = pd(19,10) + rrt(384) * density(18) 
  pd(19,18) = pd(19,18) + rrt(384) * density(10) 
  pd(09,10) = pd(09,10) + rrt(385) * density(19) 
  pd(09,19) = pd(09,19) + rrt(385) * density(10) 
  pd(10,10) = pd(10,10) - rrt(385) * density(19) 
  pd(10,19) = pd(10,19) - rrt(385) * density(10) 
  pd(19,10) = pd(19,10) - rrt(385) * density(19) 
  pd(19,19) = pd(19,19) - rrt(385) * density(10) 
  pd(20,10) = pd(20,10) + rrt(385) * density(19) 
  pd(20,19) = pd(20,19) + rrt(385) * density(10) 
  pd(09,10) = pd(09,10) + rrt(386) * density(20) 
  pd(09,20) = pd(09,20) + rrt(386) * density(10) 
  pd(10,10) = pd(10,10) - rrt(386) * density(20) 
  pd(10,20) = pd(10,20) - rrt(386) * density(10) 
  pd(20,10) = pd(20,10) - rrt(386) * density(20) 
  pd(20,20) = pd(20,20) - rrt(386) * density(10) 
  pd(21,10) = pd(21,10) + rrt(386) * density(20) 
  pd(21,20) = pd(21,20) + rrt(386) * density(10) 
  pd(09,10) = pd(09,10) + rrt(387) * density(21) 
  pd(09,21) = pd(09,21) + rrt(387) * density(10) 
  pd(10,10) = pd(10,10) - rrt(387) * density(21) 
  pd(10,21) = pd(10,21) - rrt(387) * density(10) 
  pd(21,10) = pd(21,10) - rrt(387) * density(21) 
  pd(21,21) = pd(21,21) - rrt(387) * density(10) 
  pd(22,10) = pd(22,10) + rrt(387) * density(21) 
  pd(22,21) = pd(22,21) + rrt(387) * density(10) 
  pd(03,03) = pd(03,03) - rrt(388) * density(11) 
  pd(03,11) = pd(03,11) - rrt(388) * density(03) 
  pd(10,03) = pd(10,03) + rrt(388) * density(11) 
  pd(10,11) = pd(10,11) + rrt(388) * density(03) 
  pd(11,03) = pd(11,03) - rrt(388) * density(11) 
  pd(11,11) = pd(11,11) - rrt(388) * density(03) 
  pd(15,03) = pd(15,03) + rrt(388) * density(11) 
  pd(15,11) = pd(15,11) + rrt(388) * density(03) 
  pd(10,11) = pd(10,11) + rrt(389) * density(15) 
  pd(10,15) = pd(10,15) + rrt(389) * density(11) 
  pd(11,11) = pd(11,11) - rrt(389) * density(15) 
  pd(11,15) = pd(11,15) - rrt(389) * density(11) 
  pd(15,11) = pd(15,11) - rrt(389) * density(15) 
  pd(15,15) = pd(15,15) - rrt(389) * density(11) 
  pd(16,11) = pd(16,11) + rrt(389) * density(15) 
  pd(16,15) = pd(16,15) + rrt(389) * density(11) 
  pd(10,11) = pd(10,11) + rrt(390) * density(16) 
  pd(10,16) = pd(10,16) + rrt(390) * density(11) 
  pd(11,11) = pd(11,11) - rrt(390) * density(16) 
  pd(11,16) = pd(11,16) - rrt(390) * density(11) 
  pd(16,11) = pd(16,11) - rrt(390) * density(16) 
  pd(16,16) = pd(16,16) - rrt(390) * density(11) 
  pd(17,11) = pd(17,11) + rrt(390) * density(16) 
  pd(17,16) = pd(17,16) + rrt(390) * density(11) 
  pd(10,11) = pd(10,11) + rrt(391) * density(17) 
  pd(10,17) = pd(10,17) + rrt(391) * density(11) 
  pd(11,11) = pd(11,11) - rrt(391) * density(17) 
  pd(11,17) = pd(11,17) - rrt(391) * density(11) 
  pd(17,11) = pd(17,11) - rrt(391) * density(17) 
  pd(17,17) = pd(17,17) - rrt(391) * density(11) 
  pd(18,11) = pd(18,11) + rrt(391) * density(17) 
  pd(18,17) = pd(18,17) + rrt(391) * density(11) 
  pd(10,11) = pd(10,11) + rrt(392) * density(18) 
  pd(10,18) = pd(10,18) + rrt(392) * density(11) 
  pd(11,11) = pd(11,11) - rrt(392) * density(18) 
  pd(11,18) = pd(11,18) - rrt(392) * density(11) 
  pd(18,11) = pd(18,11) - rrt(392) * density(18) 
  pd(18,18) = pd(18,18) - rrt(392) * density(11) 
  pd(19,11) = pd(19,11) + rrt(392) * density(18) 
  pd(19,18) = pd(19,18) + rrt(392) * density(11) 
  pd(10,11) = pd(10,11) + rrt(393) * density(19) 
  pd(10,19) = pd(10,19) + rrt(393) * density(11) 
  pd(11,11) = pd(11,11) - rrt(393) * density(19) 
  pd(11,19) = pd(11,19) - rrt(393) * density(11) 
  pd(19,11) = pd(19,11) - rrt(393) * density(19) 
  pd(19,19) = pd(19,19) - rrt(393) * density(11) 
  pd(20,11) = pd(20,11) + rrt(393) * density(19) 
  pd(20,19) = pd(20,19) + rrt(393) * density(11) 
  pd(10,11) = pd(10,11) + rrt(394) * density(20) 
  pd(10,20) = pd(10,20) + rrt(394) * density(11) 
  pd(11,11) = pd(11,11) - rrt(394) * density(20) 
  pd(11,20) = pd(11,20) - rrt(394) * density(11) 
  pd(20,11) = pd(20,11) - rrt(394) * density(20) 
  pd(20,20) = pd(20,20) - rrt(394) * density(11) 
  pd(21,11) = pd(21,11) + rrt(394) * density(20) 
  pd(21,20) = pd(21,20) + rrt(394) * density(11) 
  pd(10,11) = pd(10,11) + rrt(395) * density(21) 
  pd(10,21) = pd(10,21) + rrt(395) * density(11) 
  pd(11,11) = pd(11,11) - rrt(395) * density(21) 
  pd(11,21) = pd(11,21) - rrt(395) * density(11) 
  pd(21,11) = pd(21,11) - rrt(395) * density(21) 
  pd(21,21) = pd(21,21) - rrt(395) * density(11) 
  pd(22,11) = pd(22,11) + rrt(395) * density(21) 
  pd(22,21) = pd(22,21) + rrt(395) * density(11) 
  pd(03,05) = pd(03,05) + rrt(396) * density(15) 
  pd(03,15) = pd(03,15) + rrt(396) * density(05) 
  pd(05,05) = pd(05,05) - rrt(396) * density(15) 
  pd(05,15) = pd(05,15) - rrt(396) * density(05) 
  pd(09,05) = pd(09,05) + rrt(396) * density(15) 
  pd(09,15) = pd(09,15) + rrt(396) * density(05) 
  pd(15,05) = pd(15,05) - rrt(396) * density(15) 
  pd(15,15) = pd(15,15) - rrt(396) * density(05) 
  pd(05,05) = pd(05,05) - rrt(397) * density(16) 
  pd(05,16) = pd(05,16) - rrt(397) * density(05) 
  pd(09,05) = pd(09,05) + rrt(397) * density(16) 
  pd(09,16) = pd(09,16) + rrt(397) * density(05) 
  pd(15,05) = pd(15,05) + rrt(397) * density(16) 
  pd(15,16) = pd(15,16) + rrt(397) * density(05) 
  pd(16,05) = pd(16,05) - rrt(397) * density(16) 
  pd(16,16) = pd(16,16) - rrt(397) * density(05) 
  pd(05,05) = pd(05,05) - rrt(398) * density(17) 
  pd(05,17) = pd(05,17) - rrt(398) * density(05) 
  pd(09,05) = pd(09,05) + rrt(398) * density(17) 
  pd(09,17) = pd(09,17) + rrt(398) * density(05) 
  pd(16,05) = pd(16,05) + rrt(398) * density(17) 
  pd(16,17) = pd(16,17) + rrt(398) * density(05) 
  pd(17,05) = pd(17,05) - rrt(398) * density(17) 
  pd(17,17) = pd(17,17) - rrt(398) * density(05) 
  pd(05,05) = pd(05,05) - rrt(399) * density(18) 
  pd(05,18) = pd(05,18) - rrt(399) * density(05) 
  pd(09,05) = pd(09,05) + rrt(399) * density(18) 
  pd(09,18) = pd(09,18) + rrt(399) * density(05) 
  pd(17,05) = pd(17,05) + rrt(399) * density(18) 
  pd(17,18) = pd(17,18) + rrt(399) * density(05) 
  pd(18,05) = pd(18,05) - rrt(399) * density(18) 
  pd(18,18) = pd(18,18) - rrt(399) * density(05) 
  pd(05,05) = pd(05,05) - rrt(400) * density(19) 
  pd(05,19) = pd(05,19) - rrt(400) * density(05) 
  pd(09,05) = pd(09,05) + rrt(400) * density(19) 
  pd(09,19) = pd(09,19) + rrt(400) * density(05) 
  pd(18,05) = pd(18,05) + rrt(400) * density(19) 
  pd(18,19) = pd(18,19) + rrt(400) * density(05) 
  pd(19,05) = pd(19,05) - rrt(400) * density(19) 
  pd(19,19) = pd(19,19) - rrt(400) * density(05) 
  pd(05,05) = pd(05,05) - rrt(401) * density(20) 
  pd(05,20) = pd(05,20) - rrt(401) * density(05) 
  pd(09,05) = pd(09,05) + rrt(401) * density(20) 
  pd(09,20) = pd(09,20) + rrt(401) * density(05) 
  pd(19,05) = pd(19,05) + rrt(401) * density(20) 
  pd(19,20) = pd(19,20) + rrt(401) * density(05) 
  pd(20,05) = pd(20,05) - rrt(401) * density(20) 
  pd(20,20) = pd(20,20) - rrt(401) * density(05) 
  pd(05,05) = pd(05,05) - rrt(402) * density(21) 
  pd(05,21) = pd(05,21) - rrt(402) * density(05) 
  pd(09,05) = pd(09,05) + rrt(402) * density(21) 
  pd(09,21) = pd(09,21) + rrt(402) * density(05) 
  pd(20,05) = pd(20,05) + rrt(402) * density(21) 
  pd(20,21) = pd(20,21) + rrt(402) * density(05) 
  pd(21,05) = pd(21,05) - rrt(402) * density(21) 
  pd(21,21) = pd(21,21) - rrt(402) * density(05) 
  pd(05,05) = pd(05,05) - rrt(403) * density(22) 
  pd(05,22) = pd(05,22) - rrt(403) * density(05) 
  pd(09,05) = pd(09,05) + rrt(403) * density(22) 
  pd(09,22) = pd(09,22) + rrt(403) * density(05) 
  pd(21,05) = pd(21,05) + rrt(403) * density(22) 
  pd(21,22) = pd(21,22) + rrt(403) * density(05) 
  pd(22,05) = pd(22,05) - rrt(403) * density(22) 
  pd(22,22) = pd(22,22) - rrt(403) * density(05) 
  pd(03,09) = pd(03,09) + rrt(404) * density(15) 
  pd(03,15) = pd(03,15) + rrt(404) * density(09) 
  pd(09,09) = pd(09,09) - rrt(404) * density(15) 
  pd(09,15) = pd(09,15) - rrt(404) * density(09) 
  pd(10,09) = pd(10,09) + rrt(404) * density(15) 
  pd(10,15) = pd(10,15) + rrt(404) * density(09) 
  pd(15,09) = pd(15,09) - rrt(404) * density(15) 
  pd(15,15) = pd(15,15) - rrt(404) * density(09) 
  pd(09,09) = pd(09,09) - rrt(405) * density(16) 
  pd(09,16) = pd(09,16) - rrt(405) * density(09) 
  pd(10,09) = pd(10,09) + rrt(405) * density(16) 
  pd(10,16) = pd(10,16) + rrt(405) * density(09) 
  pd(15,09) = pd(15,09) + rrt(405) * density(16) 
  pd(15,16) = pd(15,16) + rrt(405) * density(09) 
  pd(16,09) = pd(16,09) - rrt(405) * density(16) 
  pd(16,16) = pd(16,16) - rrt(405) * density(09) 
  pd(09,09) = pd(09,09) - rrt(406) * density(17) 
  pd(09,17) = pd(09,17) - rrt(406) * density(09) 
  pd(10,09) = pd(10,09) + rrt(406) * density(17) 
  pd(10,17) = pd(10,17) + rrt(406) * density(09) 
  pd(16,09) = pd(16,09) + rrt(406) * density(17) 
  pd(16,17) = pd(16,17) + rrt(406) * density(09) 
  pd(17,09) = pd(17,09) - rrt(406) * density(17) 
  pd(17,17) = pd(17,17) - rrt(406) * density(09) 
  pd(09,09) = pd(09,09) - rrt(407) * density(18) 
  pd(09,18) = pd(09,18) - rrt(407) * density(09) 
  pd(10,09) = pd(10,09) + rrt(407) * density(18) 
  pd(10,18) = pd(10,18) + rrt(407) * density(09) 
  pd(17,09) = pd(17,09) + rrt(407) * density(18) 
  pd(17,18) = pd(17,18) + rrt(407) * density(09) 
  pd(18,09) = pd(18,09) - rrt(407) * density(18) 
  pd(18,18) = pd(18,18) - rrt(407) * density(09) 
  pd(09,09) = pd(09,09) - rrt(408) * density(19) 
  pd(09,19) = pd(09,19) - rrt(408) * density(09) 
  pd(10,09) = pd(10,09) + rrt(408) * density(19) 
  pd(10,19) = pd(10,19) + rrt(408) * density(09) 
  pd(18,09) = pd(18,09) + rrt(408) * density(19) 
  pd(18,19) = pd(18,19) + rrt(408) * density(09) 
  pd(19,09) = pd(19,09) - rrt(408) * density(19) 
  pd(19,19) = pd(19,19) - rrt(408) * density(09) 
  pd(09,09) = pd(09,09) - rrt(409) * density(20) 
  pd(09,20) = pd(09,20) - rrt(409) * density(09) 
  pd(10,09) = pd(10,09) + rrt(409) * density(20) 
  pd(10,20) = pd(10,20) + rrt(409) * density(09) 
  pd(19,09) = pd(19,09) + rrt(409) * density(20) 
  pd(19,20) = pd(19,20) + rrt(409) * density(09) 
  pd(20,09) = pd(20,09) - rrt(409) * density(20) 
  pd(20,20) = pd(20,20) - rrt(409) * density(09) 
  pd(09,09) = pd(09,09) - rrt(410) * density(21) 
  pd(09,21) = pd(09,21) - rrt(410) * density(09) 
  pd(10,09) = pd(10,09) + rrt(410) * density(21) 
  pd(10,21) = pd(10,21) + rrt(410) * density(09) 
  pd(20,09) = pd(20,09) + rrt(410) * density(21) 
  pd(20,21) = pd(20,21) + rrt(410) * density(09) 
  pd(21,09) = pd(21,09) - rrt(410) * density(21) 
  pd(21,21) = pd(21,21) - rrt(410) * density(09) 
  pd(09,09) = pd(09,09) - rrt(411) * density(22) 
  pd(09,22) = pd(09,22) - rrt(411) * density(09) 
  pd(10,09) = pd(10,09) + rrt(411) * density(22) 
  pd(10,22) = pd(10,22) + rrt(411) * density(09) 
  pd(21,09) = pd(21,09) + rrt(411) * density(22) 
  pd(21,22) = pd(21,22) + rrt(411) * density(09) 
  pd(22,09) = pd(22,09) - rrt(411) * density(22) 
  pd(22,22) = pd(22,22) - rrt(411) * density(09) 
  pd(03,10) = pd(03,10) + rrt(412) * density(15) 
  pd(03,15) = pd(03,15) + rrt(412) * density(10) 
  pd(10,10) = pd(10,10) - rrt(412) * density(15) 
  pd(10,15) = pd(10,15) - rrt(412) * density(10) 
  pd(11,10) = pd(11,10) + rrt(412) * density(15) 
  pd(11,15) = pd(11,15) + rrt(412) * density(10) 
  pd(15,10) = pd(15,10) - rrt(412) * density(15) 
  pd(15,15) = pd(15,15) - rrt(412) * density(10) 
  pd(10,10) = pd(10,10) - rrt(413) * density(16) 
  pd(10,16) = pd(10,16) - rrt(413) * density(10) 
  pd(11,10) = pd(11,10) + rrt(413) * density(16) 
  pd(11,16) = pd(11,16) + rrt(413) * density(10) 
  pd(15,10) = pd(15,10) + rrt(413) * density(16) 
  pd(15,16) = pd(15,16) + rrt(413) * density(10) 
  pd(16,10) = pd(16,10) - rrt(413) * density(16) 
  pd(16,16) = pd(16,16) - rrt(413) * density(10) 
  pd(10,10) = pd(10,10) - rrt(414) * density(17) 
  pd(10,17) = pd(10,17) - rrt(414) * density(10) 
  pd(11,10) = pd(11,10) + rrt(414) * density(17) 
  pd(11,17) = pd(11,17) + rrt(414) * density(10) 
  pd(16,10) = pd(16,10) + rrt(414) * density(17) 
  pd(16,17) = pd(16,17) + rrt(414) * density(10) 
  pd(17,10) = pd(17,10) - rrt(414) * density(17) 
  pd(17,17) = pd(17,17) - rrt(414) * density(10) 
  pd(10,10) = pd(10,10) - rrt(415) * density(18) 
  pd(10,18) = pd(10,18) - rrt(415) * density(10) 
  pd(11,10) = pd(11,10) + rrt(415) * density(18) 
  pd(11,18) = pd(11,18) + rrt(415) * density(10) 
  pd(17,10) = pd(17,10) + rrt(415) * density(18) 
  pd(17,18) = pd(17,18) + rrt(415) * density(10) 
  pd(18,10) = pd(18,10) - rrt(415) * density(18) 
  pd(18,18) = pd(18,18) - rrt(415) * density(10) 
  pd(10,10) = pd(10,10) - rrt(416) * density(19) 
  pd(10,19) = pd(10,19) - rrt(416) * density(10) 
  pd(11,10) = pd(11,10) + rrt(416) * density(19) 
  pd(11,19) = pd(11,19) + rrt(416) * density(10) 
  pd(18,10) = pd(18,10) + rrt(416) * density(19) 
  pd(18,19) = pd(18,19) + rrt(416) * density(10) 
  pd(19,10) = pd(19,10) - rrt(416) * density(19) 
  pd(19,19) = pd(19,19) - rrt(416) * density(10) 
  pd(10,10) = pd(10,10) - rrt(417) * density(20) 
  pd(10,20) = pd(10,20) - rrt(417) * density(10) 
  pd(11,10) = pd(11,10) + rrt(417) * density(20) 
  pd(11,20) = pd(11,20) + rrt(417) * density(10) 
  pd(19,10) = pd(19,10) + rrt(417) * density(20) 
  pd(19,20) = pd(19,20) + rrt(417) * density(10) 
  pd(20,10) = pd(20,10) - rrt(417) * density(20) 
  pd(20,20) = pd(20,20) - rrt(417) * density(10) 
  pd(10,10) = pd(10,10) - rrt(418) * density(21) 
  pd(10,21) = pd(10,21) - rrt(418) * density(10) 
  pd(11,10) = pd(11,10) + rrt(418) * density(21) 
  pd(11,21) = pd(11,21) + rrt(418) * density(10) 
  pd(20,10) = pd(20,10) + rrt(418) * density(21) 
  pd(20,21) = pd(20,21) + rrt(418) * density(10) 
  pd(21,10) = pd(21,10) - rrt(418) * density(21) 
  pd(21,21) = pd(21,21) - rrt(418) * density(10) 
  pd(10,10) = pd(10,10) - rrt(419) * density(22) 
  pd(10,22) = pd(10,22) - rrt(419) * density(10) 
  pd(11,10) = pd(11,10) + rrt(419) * density(22) 
  pd(11,22) = pd(11,22) + rrt(419) * density(10) 
  pd(21,10) = pd(21,10) + rrt(419) * density(22) 
  pd(21,22) = pd(21,22) + rrt(419) * density(10) 
  pd(22,10) = pd(22,10) - rrt(419) * density(22) 
  pd(22,22) = pd(22,22) - rrt(419) * density(10) 
  pd(03,03) = pd(03,03) - rrt(420) * density(09) 
  pd(03,09) = pd(03,09) - rrt(420) * density(03) 
  pd(05,03) = pd(05,03) + rrt(420) * density(09) 
  pd(05,09) = pd(05,09) + rrt(420) * density(03) 
  pd(09,03) = pd(09,03) - rrt(420) * density(09) 
  pd(09,09) = pd(09,09) - rrt(420) * density(03) 
  pd(16,03) = pd(16,03) + rrt(420) * density(09) 
  pd(16,09) = pd(16,09) + rrt(420) * density(03) 
  pd(05,09) = pd(05,09) + rrt(421) * density(15) 
  pd(05,15) = pd(05,15) + rrt(421) * density(09) 
  pd(09,09) = pd(09,09) - rrt(421) * density(15) 
  pd(09,15) = pd(09,15) - rrt(421) * density(09) 
  pd(15,09) = pd(15,09) - rrt(421) * density(15) 
  pd(15,15) = pd(15,15) - rrt(421) * density(09) 
  pd(17,09) = pd(17,09) + rrt(421) * density(15) 
  pd(17,15) = pd(17,15) + rrt(421) * density(09) 
  pd(05,09) = pd(05,09) + rrt(422) * density(16) 
  pd(05,16) = pd(05,16) + rrt(422) * density(09) 
  pd(09,09) = pd(09,09) - rrt(422) * density(16) 
  pd(09,16) = pd(09,16) - rrt(422) * density(09) 
  pd(16,09) = pd(16,09) - rrt(422) * density(16) 
  pd(16,16) = pd(16,16) - rrt(422) * density(09) 
  pd(18,09) = pd(18,09) + rrt(422) * density(16) 
  pd(18,16) = pd(18,16) + rrt(422) * density(09) 
  pd(05,09) = pd(05,09) + rrt(423) * density(17) 
  pd(05,17) = pd(05,17) + rrt(423) * density(09) 
  pd(09,09) = pd(09,09) - rrt(423) * density(17) 
  pd(09,17) = pd(09,17) - rrt(423) * density(09) 
  pd(17,09) = pd(17,09) - rrt(423) * density(17) 
  pd(17,17) = pd(17,17) - rrt(423) * density(09) 
  pd(19,09) = pd(19,09) + rrt(423) * density(17) 
  pd(19,17) = pd(19,17) + rrt(423) * density(09) 
  pd(05,09) = pd(05,09) + rrt(424) * density(18) 
  pd(05,18) = pd(05,18) + rrt(424) * density(09) 
  pd(09,09) = pd(09,09) - rrt(424) * density(18) 
  pd(09,18) = pd(09,18) - rrt(424) * density(09) 
  pd(18,09) = pd(18,09) - rrt(424) * density(18) 
  pd(18,18) = pd(18,18) - rrt(424) * density(09) 
  pd(20,09) = pd(20,09) + rrt(424) * density(18) 
  pd(20,18) = pd(20,18) + rrt(424) * density(09) 
  pd(05,09) = pd(05,09) + rrt(425) * density(19) 
  pd(05,19) = pd(05,19) + rrt(425) * density(09) 
  pd(09,09) = pd(09,09) - rrt(425) * density(19) 
  pd(09,19) = pd(09,19) - rrt(425) * density(09) 
  pd(19,09) = pd(19,09) - rrt(425) * density(19) 
  pd(19,19) = pd(19,19) - rrt(425) * density(09) 
  pd(21,09) = pd(21,09) + rrt(425) * density(19) 
  pd(21,19) = pd(21,19) + rrt(425) * density(09) 
  pd(05,09) = pd(05,09) + rrt(426) * density(20) 
  pd(05,20) = pd(05,20) + rrt(426) * density(09) 
  pd(09,09) = pd(09,09) - rrt(426) * density(20) 
  pd(09,20) = pd(09,20) - rrt(426) * density(09) 
  pd(20,09) = pd(20,09) - rrt(426) * density(20) 
  pd(20,20) = pd(20,20) - rrt(426) * density(09) 
  pd(22,09) = pd(22,09) + rrt(426) * density(20) 
  pd(22,20) = pd(22,20) + rrt(426) * density(09) 
  pd(03,03) = pd(03,03) - rrt(427) * density(10) 
  pd(03,10) = pd(03,10) - rrt(427) * density(03) 
  pd(09,03) = pd(09,03) + rrt(427) * density(10) 
  pd(09,10) = pd(09,10) + rrt(427) * density(03) 
  pd(10,03) = pd(10,03) - rrt(427) * density(10) 
  pd(10,10) = pd(10,10) - rrt(427) * density(03) 
  pd(16,03) = pd(16,03) + rrt(427) * density(10) 
  pd(16,10) = pd(16,10) + rrt(427) * density(03) 
  pd(09,10) = pd(09,10) + rrt(428) * density(15) 
  pd(09,15) = pd(09,15) + rrt(428) * density(10) 
  pd(10,10) = pd(10,10) - rrt(428) * density(15) 
  pd(10,15) = pd(10,15) - rrt(428) * density(10) 
  pd(15,10) = pd(15,10) - rrt(428) * density(15) 
  pd(15,15) = pd(15,15) - rrt(428) * density(10) 
  pd(17,10) = pd(17,10) + rrt(428) * density(15) 
  pd(17,15) = pd(17,15) + rrt(428) * density(10) 
  pd(09,10) = pd(09,10) + rrt(429) * density(16) 
  pd(09,16) = pd(09,16) + rrt(429) * density(10) 
  pd(10,10) = pd(10,10) - rrt(429) * density(16) 
  pd(10,16) = pd(10,16) - rrt(429) * density(10) 
  pd(16,10) = pd(16,10) - rrt(429) * density(16) 
  pd(16,16) = pd(16,16) - rrt(429) * density(10) 
  pd(18,10) = pd(18,10) + rrt(429) * density(16) 
  pd(18,16) = pd(18,16) + rrt(429) * density(10) 
  pd(09,10) = pd(09,10) + rrt(430) * density(17) 
  pd(09,17) = pd(09,17) + rrt(430) * density(10) 
  pd(10,10) = pd(10,10) - rrt(430) * density(17) 
  pd(10,17) = pd(10,17) - rrt(430) * density(10) 
  pd(17,10) = pd(17,10) - rrt(430) * density(17) 
  pd(17,17) = pd(17,17) - rrt(430) * density(10) 
  pd(19,10) = pd(19,10) + rrt(430) * density(17) 
  pd(19,17) = pd(19,17) + rrt(430) * density(10) 
  pd(09,10) = pd(09,10) + rrt(431) * density(18) 
  pd(09,18) = pd(09,18) + rrt(431) * density(10) 
  pd(10,10) = pd(10,10) - rrt(431) * density(18) 
  pd(10,18) = pd(10,18) - rrt(431) * density(10) 
  pd(18,10) = pd(18,10) - rrt(431) * density(18) 
  pd(18,18) = pd(18,18) - rrt(431) * density(10) 
  pd(20,10) = pd(20,10) + rrt(431) * density(18) 
  pd(20,18) = pd(20,18) + rrt(431) * density(10) 
  pd(09,10) = pd(09,10) + rrt(432) * density(19) 
  pd(09,19) = pd(09,19) + rrt(432) * density(10) 
  pd(10,10) = pd(10,10) - rrt(432) * density(19) 
  pd(10,19) = pd(10,19) - rrt(432) * density(10) 
  pd(19,10) = pd(19,10) - rrt(432) * density(19) 
  pd(19,19) = pd(19,19) - rrt(432) * density(10) 
  pd(21,10) = pd(21,10) + rrt(432) * density(19) 
  pd(21,19) = pd(21,19) + rrt(432) * density(10) 
  pd(09,10) = pd(09,10) + rrt(433) * density(20) 
  pd(09,20) = pd(09,20) + rrt(433) * density(10) 
  pd(10,10) = pd(10,10) - rrt(433) * density(20) 
  pd(10,20) = pd(10,20) - rrt(433) * density(10) 
  pd(20,10) = pd(20,10) - rrt(433) * density(20) 
  pd(20,20) = pd(20,20) - rrt(433) * density(10) 
  pd(22,10) = pd(22,10) + rrt(433) * density(20) 
  pd(22,20) = pd(22,20) + rrt(433) * density(10) 
  pd(03,03) = pd(03,03) - rrt(434) * density(11) 
  pd(03,11) = pd(03,11) - rrt(434) * density(03) 
  pd(10,03) = pd(10,03) + rrt(434) * density(11) 
  pd(10,11) = pd(10,11) + rrt(434) * density(03) 
  pd(11,03) = pd(11,03) - rrt(434) * density(11) 
  pd(11,11) = pd(11,11) - rrt(434) * density(03) 
  pd(16,03) = pd(16,03) + rrt(434) * density(11) 
  pd(16,11) = pd(16,11) + rrt(434) * density(03) 
  pd(10,11) = pd(10,11) + rrt(435) * density(15) 
  pd(10,15) = pd(10,15) + rrt(435) * density(11) 
  pd(11,11) = pd(11,11) - rrt(435) * density(15) 
  pd(11,15) = pd(11,15) - rrt(435) * density(11) 
  pd(15,11) = pd(15,11) - rrt(435) * density(15) 
  pd(15,15) = pd(15,15) - rrt(435) * density(11) 
  pd(17,11) = pd(17,11) + rrt(435) * density(15) 
  pd(17,15) = pd(17,15) + rrt(435) * density(11) 
  pd(10,11) = pd(10,11) + rrt(436) * density(16) 
  pd(10,16) = pd(10,16) + rrt(436) * density(11) 
  pd(11,11) = pd(11,11) - rrt(436) * density(16) 
  pd(11,16) = pd(11,16) - rrt(436) * density(11) 
  pd(16,11) = pd(16,11) - rrt(436) * density(16) 
  pd(16,16) = pd(16,16) - rrt(436) * density(11) 
  pd(18,11) = pd(18,11) + rrt(436) * density(16) 
  pd(18,16) = pd(18,16) + rrt(436) * density(11) 
  pd(10,11) = pd(10,11) + rrt(437) * density(17) 
  pd(10,17) = pd(10,17) + rrt(437) * density(11) 
  pd(11,11) = pd(11,11) - rrt(437) * density(17) 
  pd(11,17) = pd(11,17) - rrt(437) * density(11) 
  pd(17,11) = pd(17,11) - rrt(437) * density(17) 
  pd(17,17) = pd(17,17) - rrt(437) * density(11) 
  pd(19,11) = pd(19,11) + rrt(437) * density(17) 
  pd(19,17) = pd(19,17) + rrt(437) * density(11) 
  pd(10,11) = pd(10,11) + rrt(438) * density(18) 
  pd(10,18) = pd(10,18) + rrt(438) * density(11) 
  pd(11,11) = pd(11,11) - rrt(438) * density(18) 
  pd(11,18) = pd(11,18) - rrt(438) * density(11) 
  pd(18,11) = pd(18,11) - rrt(438) * density(18) 
  pd(18,18) = pd(18,18) - rrt(438) * density(11) 
  pd(20,11) = pd(20,11) + rrt(438) * density(18) 
  pd(20,18) = pd(20,18) + rrt(438) * density(11) 
  pd(10,11) = pd(10,11) + rrt(439) * density(19) 
  pd(10,19) = pd(10,19) + rrt(439) * density(11) 
  pd(11,11) = pd(11,11) - rrt(439) * density(19) 
  pd(11,19) = pd(11,19) - rrt(439) * density(11) 
  pd(19,11) = pd(19,11) - rrt(439) * density(19) 
  pd(19,19) = pd(19,19) - rrt(439) * density(11) 
  pd(21,11) = pd(21,11) + rrt(439) * density(19) 
  pd(21,19) = pd(21,19) + rrt(439) * density(11) 
  pd(10,11) = pd(10,11) + rrt(440) * density(20) 
  pd(10,20) = pd(10,20) + rrt(440) * density(11) 
  pd(11,11) = pd(11,11) - rrt(440) * density(20) 
  pd(11,20) = pd(11,20) - rrt(440) * density(11) 
  pd(20,11) = pd(20,11) - rrt(440) * density(20) 
  pd(20,20) = pd(20,20) - rrt(440) * density(11) 
  pd(22,11) = pd(22,11) + rrt(440) * density(20) 
  pd(22,20) = pd(22,20) + rrt(440) * density(11) 
  pd(03,05) = pd(03,05) + rrt(441) * density(16) 
  pd(03,16) = pd(03,16) + rrt(441) * density(05) 
  pd(05,05) = pd(05,05) - rrt(441) * density(16) 
  pd(05,16) = pd(05,16) - rrt(441) * density(05) 
  pd(09,05) = pd(09,05) + rrt(441) * density(16) 
  pd(09,16) = pd(09,16) + rrt(441) * density(05) 
  pd(16,05) = pd(16,05) - rrt(441) * density(16) 
  pd(16,16) = pd(16,16) - rrt(441) * density(05) 
  pd(05,05) = pd(05,05) - rrt(442) * density(17) 
  pd(05,17) = pd(05,17) - rrt(442) * density(05) 
  pd(09,05) = pd(09,05) + rrt(442) * density(17) 
  pd(09,17) = pd(09,17) + rrt(442) * density(05) 
  pd(15,05) = pd(15,05) + rrt(442) * density(17) 
  pd(15,17) = pd(15,17) + rrt(442) * density(05) 
  pd(17,05) = pd(17,05) - rrt(442) * density(17) 
  pd(17,17) = pd(17,17) - rrt(442) * density(05) 
  pd(05,05) = pd(05,05) - rrt(443) * density(18) 
  pd(05,18) = pd(05,18) - rrt(443) * density(05) 
  pd(09,05) = pd(09,05) + rrt(443) * density(18) 
  pd(09,18) = pd(09,18) + rrt(443) * density(05) 
  pd(16,05) = pd(16,05) + rrt(443) * density(18) 
  pd(16,18) = pd(16,18) + rrt(443) * density(05) 
  pd(18,05) = pd(18,05) - rrt(443) * density(18) 
  pd(18,18) = pd(18,18) - rrt(443) * density(05) 
  pd(05,05) = pd(05,05) - rrt(444) * density(19) 
  pd(05,19) = pd(05,19) - rrt(444) * density(05) 
  pd(09,05) = pd(09,05) + rrt(444) * density(19) 
  pd(09,19) = pd(09,19) + rrt(444) * density(05) 
  pd(17,05) = pd(17,05) + rrt(444) * density(19) 
  pd(17,19) = pd(17,19) + rrt(444) * density(05) 
  pd(19,05) = pd(19,05) - rrt(444) * density(19) 
  pd(19,19) = pd(19,19) - rrt(444) * density(05) 
  pd(05,05) = pd(05,05) - rrt(445) * density(20) 
  pd(05,20) = pd(05,20) - rrt(445) * density(05) 
  pd(09,05) = pd(09,05) + rrt(445) * density(20) 
  pd(09,20) = pd(09,20) + rrt(445) * density(05) 
  pd(18,05) = pd(18,05) + rrt(445) * density(20) 
  pd(18,20) = pd(18,20) + rrt(445) * density(05) 
  pd(20,05) = pd(20,05) - rrt(445) * density(20) 
  pd(20,20) = pd(20,20) - rrt(445) * density(05) 
  pd(05,05) = pd(05,05) - rrt(446) * density(21) 
  pd(05,21) = pd(05,21) - rrt(446) * density(05) 
  pd(09,05) = pd(09,05) + rrt(446) * density(21) 
  pd(09,21) = pd(09,21) + rrt(446) * density(05) 
  pd(19,05) = pd(19,05) + rrt(446) * density(21) 
  pd(19,21) = pd(19,21) + rrt(446) * density(05) 
  pd(21,05) = pd(21,05) - rrt(446) * density(21) 
  pd(21,21) = pd(21,21) - rrt(446) * density(05) 
  pd(05,05) = pd(05,05) - rrt(447) * density(22) 
  pd(05,22) = pd(05,22) - rrt(447) * density(05) 
  pd(09,05) = pd(09,05) + rrt(447) * density(22) 
  pd(09,22) = pd(09,22) + rrt(447) * density(05) 
  pd(20,05) = pd(20,05) + rrt(447) * density(22) 
  pd(20,22) = pd(20,22) + rrt(447) * density(05) 
  pd(22,05) = pd(22,05) - rrt(447) * density(22) 
  pd(22,22) = pd(22,22) - rrt(447) * density(05) 
  pd(03,09) = pd(03,09) + rrt(448) * density(16) 
  pd(03,16) = pd(03,16) + rrt(448) * density(09) 
  pd(09,09) = pd(09,09) - rrt(448) * density(16) 
  pd(09,16) = pd(09,16) - rrt(448) * density(09) 
  pd(10,09) = pd(10,09) + rrt(448) * density(16) 
  pd(10,16) = pd(10,16) + rrt(448) * density(09) 
  pd(16,09) = pd(16,09) - rrt(448) * density(16) 
  pd(16,16) = pd(16,16) - rrt(448) * density(09) 
  pd(09,09) = pd(09,09) - rrt(449) * density(17) 
  pd(09,17) = pd(09,17) - rrt(449) * density(09) 
  pd(10,09) = pd(10,09) + rrt(449) * density(17) 
  pd(10,17) = pd(10,17) + rrt(449) * density(09) 
  pd(15,09) = pd(15,09) + rrt(449) * density(17) 
  pd(15,17) = pd(15,17) + rrt(449) * density(09) 
  pd(17,09) = pd(17,09) - rrt(449) * density(17) 
  pd(17,17) = pd(17,17) - rrt(449) * density(09) 
  pd(09,09) = pd(09,09) - rrt(450) * density(18) 
  pd(09,18) = pd(09,18) - rrt(450) * density(09) 
  pd(10,09) = pd(10,09) + rrt(450) * density(18) 
  pd(10,18) = pd(10,18) + rrt(450) * density(09) 
  pd(16,09) = pd(16,09) + rrt(450) * density(18) 
  pd(16,18) = pd(16,18) + rrt(450) * density(09) 
  pd(18,09) = pd(18,09) - rrt(450) * density(18) 
  pd(18,18) = pd(18,18) - rrt(450) * density(09) 
  pd(09,09) = pd(09,09) - rrt(451) * density(19) 
  pd(09,19) = pd(09,19) - rrt(451) * density(09) 
  pd(10,09) = pd(10,09) + rrt(451) * density(19) 
  pd(10,19) = pd(10,19) + rrt(451) * density(09) 
  pd(17,09) = pd(17,09) + rrt(451) * density(19) 
  pd(17,19) = pd(17,19) + rrt(451) * density(09) 
  pd(19,09) = pd(19,09) - rrt(451) * density(19) 
  pd(19,19) = pd(19,19) - rrt(451) * density(09) 
  pd(09,09) = pd(09,09) - rrt(452) * density(20) 
  pd(09,20) = pd(09,20) - rrt(452) * density(09) 
  pd(10,09) = pd(10,09) + rrt(452) * density(20) 
  pd(10,20) = pd(10,20) + rrt(452) * density(09) 
  pd(18,09) = pd(18,09) + rrt(452) * density(20) 
  pd(18,20) = pd(18,20) + rrt(452) * density(09) 
  pd(20,09) = pd(20,09) - rrt(452) * density(20) 
  pd(20,20) = pd(20,20) - rrt(452) * density(09) 
  pd(09,09) = pd(09,09) - rrt(453) * density(21) 
  pd(09,21) = pd(09,21) - rrt(453) * density(09) 
  pd(10,09) = pd(10,09) + rrt(453) * density(21) 
  pd(10,21) = pd(10,21) + rrt(453) * density(09) 
  pd(19,09) = pd(19,09) + rrt(453) * density(21) 
  pd(19,21) = pd(19,21) + rrt(453) * density(09) 
  pd(21,09) = pd(21,09) - rrt(453) * density(21) 
  pd(21,21) = pd(21,21) - rrt(453) * density(09) 
  pd(09,09) = pd(09,09) - rrt(454) * density(22) 
  pd(09,22) = pd(09,22) - rrt(454) * density(09) 
  pd(10,09) = pd(10,09) + rrt(454) * density(22) 
  pd(10,22) = pd(10,22) + rrt(454) * density(09) 
  pd(20,09) = pd(20,09) + rrt(454) * density(22) 
  pd(20,22) = pd(20,22) + rrt(454) * density(09) 
  pd(22,09) = pd(22,09) - rrt(454) * density(22) 
  pd(22,22) = pd(22,22) - rrt(454) * density(09) 
  pd(03,10) = pd(03,10) + rrt(455) * density(16) 
  pd(03,16) = pd(03,16) + rrt(455) * density(10) 
  pd(10,10) = pd(10,10) - rrt(455) * density(16) 
  pd(10,16) = pd(10,16) - rrt(455) * density(10) 
  pd(11,10) = pd(11,10) + rrt(455) * density(16) 
  pd(11,16) = pd(11,16) + rrt(455) * density(10) 
  pd(16,10) = pd(16,10) - rrt(455) * density(16) 
  pd(16,16) = pd(16,16) - rrt(455) * density(10) 
  pd(10,10) = pd(10,10) - rrt(456) * density(17) 
  pd(10,17) = pd(10,17) - rrt(456) * density(10) 
  pd(11,10) = pd(11,10) + rrt(456) * density(17) 
  pd(11,17) = pd(11,17) + rrt(456) * density(10) 
  pd(15,10) = pd(15,10) + rrt(456) * density(17) 
  pd(15,17) = pd(15,17) + rrt(456) * density(10) 
  pd(17,10) = pd(17,10) - rrt(456) * density(17) 
  pd(17,17) = pd(17,17) - rrt(456) * density(10) 
  pd(10,10) = pd(10,10) - rrt(457) * density(18) 
  pd(10,18) = pd(10,18) - rrt(457) * density(10) 
  pd(11,10) = pd(11,10) + rrt(457) * density(18) 
  pd(11,18) = pd(11,18) + rrt(457) * density(10) 
  pd(16,10) = pd(16,10) + rrt(457) * density(18) 
  pd(16,18) = pd(16,18) + rrt(457) * density(10) 
  pd(18,10) = pd(18,10) - rrt(457) * density(18) 
  pd(18,18) = pd(18,18) - rrt(457) * density(10) 
  pd(10,10) = pd(10,10) - rrt(458) * density(19) 
  pd(10,19) = pd(10,19) - rrt(458) * density(10) 
  pd(11,10) = pd(11,10) + rrt(458) * density(19) 
  pd(11,19) = pd(11,19) + rrt(458) * density(10) 
  pd(17,10) = pd(17,10) + rrt(458) * density(19) 
  pd(17,19) = pd(17,19) + rrt(458) * density(10) 
  pd(19,10) = pd(19,10) - rrt(458) * density(19) 
  pd(19,19) = pd(19,19) - rrt(458) * density(10) 
  pd(10,10) = pd(10,10) - rrt(459) * density(20) 
  pd(10,20) = pd(10,20) - rrt(459) * density(10) 
  pd(11,10) = pd(11,10) + rrt(459) * density(20) 
  pd(11,20) = pd(11,20) + rrt(459) * density(10) 
  pd(18,10) = pd(18,10) + rrt(459) * density(20) 
  pd(18,20) = pd(18,20) + rrt(459) * density(10) 
  pd(20,10) = pd(20,10) - rrt(459) * density(20) 
  pd(20,20) = pd(20,20) - rrt(459) * density(10) 
  pd(10,10) = pd(10,10) - rrt(460) * density(21) 
  pd(10,21) = pd(10,21) - rrt(460) * density(10) 
  pd(11,10) = pd(11,10) + rrt(460) * density(21) 
  pd(11,21) = pd(11,21) + rrt(460) * density(10) 
  pd(19,10) = pd(19,10) + rrt(460) * density(21) 
  pd(19,21) = pd(19,21) + rrt(460) * density(10) 
  pd(21,10) = pd(21,10) - rrt(460) * density(21) 
  pd(21,21) = pd(21,21) - rrt(460) * density(10) 
  pd(10,10) = pd(10,10) - rrt(461) * density(22) 
  pd(10,22) = pd(10,22) - rrt(461) * density(10) 
  pd(11,10) = pd(11,10) + rrt(461) * density(22) 
  pd(11,22) = pd(11,22) + rrt(461) * density(10) 
  pd(20,10) = pd(20,10) + rrt(461) * density(22) 
  pd(20,22) = pd(20,22) + rrt(461) * density(10) 
  pd(22,10) = pd(22,10) - rrt(461) * density(22) 
  pd(22,22) = pd(22,22) - rrt(461) * density(10) 
  pd(03,25) = pd(03,25) + rrt(462) 
  pd(25,25) = pd(25,25) - rrt(462) 
  pd(03,23) = pd(03,23) + rrt(463) 
  pd(23,23) = pd(23,23) - rrt(463) 
  pd(03,24) = pd(03,24) + rrt(464) 
  pd(24,24) = pd(24,24) - rrt(464) 
  pd(03,26) = pd(03,26) + rrt(465) 
  pd(26,26) = pd(26,26) - rrt(465) 
  pd(24,25) = pd(24,25) + rrt(466) 
  pd(25,25) = pd(25,25) - rrt(466) 
  pd(23,23) = pd(23,23) - rrt(467) 
  pd(24,23) = pd(24,23) + rrt(467) 
  pd(24,26) = pd(24,26) + rrt(469) 
  pd(26,26) = pd(26,26) - rrt(469) 
  pd(21,22) = pd(21,22) + rrt(470) 
  pd(22,22) = pd(22,22) - rrt(470) 
  pd(20,21) = pd(20,21) + rrt(471) 
  pd(21,21) = pd(21,21) - rrt(471) 
  pd(19,20) = pd(19,20) + rrt(472) 
  pd(20,20) = pd(20,20) - rrt(472) 
  pd(18,19) = pd(18,19) + rrt(473) 
  pd(19,19) = pd(19,19) - rrt(473) 
  pd(17,18) = pd(17,18) + rrt(474) 
  pd(18,18) = pd(18,18) - rrt(474) 
  pd(16,17) = pd(16,17) + rrt(475) 
  pd(17,17) = pd(17,17) - rrt(475) 
  pd(15,16) = pd(15,16) + rrt(476) 
  pd(16,16) = pd(16,16) - rrt(476) 
  pd(03,15) = pd(03,15) + rrt(477) 
  pd(15,15) = pd(15,15) - rrt(477) 
  pd(10,11) = pd(10,11) + rrt(478) 
  pd(11,11) = pd(11,11) - rrt(478) 
  pd(09,10) = pd(09,10) + rrt(479) 
  pd(10,10) = pd(10,10) - rrt(479) 
  pd(05,09) = pd(05,09) + rrt(480) 
  pd(09,09) = pd(09,09) - rrt(480) 
  pd(05,12) = pd(05,12) + rrt(481) 
  pd(12,12) = pd(12,12) - rrt(481) 
  pd(08,08) = pd(08,08) - rrt(482) * density(45) 
  pd(08,45) = pd(08,45) - rrt(482) * density(08) 
  pd(40,08) = pd(40,08) + rrt(482) * density(45) 
  pd(40,45) = pd(40,45) + rrt(482) * density(08) 
  pd(45,08) = pd(45,08) - rrt(482) * density(45) 
  pd(45,45) = pd(45,45) - rrt(482) * density(08) 
  pd(08,40) = pd(08,40) + rrt(483) 
  pd(40,40) = pd(40,40) - rrt(483) 
  pd(45,40) = pd(45,40) + rrt(483) 
  pd(40,40) = pd(40,40) - rrt(484) * density(45) 
  pd(40,45) = pd(40,45) - rrt(484) * density(40) 
  pd(41,40) = pd(41,40) + rrt(484) * density(45) 
  pd(41,45) = pd(41,45) + rrt(484) * density(40) 
  pd(44,40) = pd(44,40) + rrt(484) * density(45) 
  pd(44,45) = pd(44,45) + rrt(484) * density(40) 
  pd(45,40) = pd(45,40) - rrt(484) * density(45) 
  pd(45,45) = pd(45,45) - rrt(484) * density(40) 
  pd(41,41) = pd(41,41) - rrt(485) * density(45) 
  pd(41,45) = pd(41,45) - rrt(485) * density(41) 
  pd(42,41) = pd(42,41) + rrt(485) * density(45) 
  pd(42,45) = pd(42,45) + rrt(485) * density(41) 
  pd(44,41) = pd(44,41) + rrt(485) * density(45) 
  pd(44,45) = pd(44,45) + rrt(485) * density(41) 
  pd(45,41) = pd(45,41) - rrt(485) * density(45) 
  pd(45,45) = pd(45,45) - rrt(485) * density(41) 
  pd(42,42) = pd(42,42) - rrt(486) * density(45) 
  pd(42,45) = pd(42,45) - rrt(486) * density(42) 
  pd(43,42) = pd(43,42) + rrt(486) * density(45) 
  pd(43,45) = pd(43,45) + rrt(486) * density(42) 
  pd(44,42) = pd(44,42) + rrt(486) * density(45) 
  pd(44,45) = pd(44,45) + rrt(486) * density(42) 
  pd(45,42) = pd(45,42) - rrt(486) * density(45) 
  pd(45,45) = pd(45,45) - rrt(486) * density(42) 
  pd(03,43) = pd(03,43) + rrt(487) * density(43) * 2.0d0
  pd(43,43) = pd(43,43) - rrt(487) * density(43) * 4.0d0
  pd(45,43) = pd(45,43) + rrt(487) * density(43) * 4.0d0
  pd(05,44) = pd(05,44) + rrt(488) * density(44) * 2.0d0
  pd(44,44) = pd(44,44) - rrt(488) * density(44) * 4.0d0
  pd(45,44) = pd(45,44) + rrt(488) * density(44) * 4.0d0
  pd(08,08) = pd(08,08) - rrt(489) * density(45)**2 
  pd(08,45) = pd(08,45) - rrt(489) * density(08) * density(45) * 2.0d0
  pd(41,08) = pd(41,08) + rrt(489) * density(45)**2 
  pd(41,45) = pd(41,45) + rrt(489) * density(08) * density(45) * 2.0d0
  pd(44,08) = pd(44,08) + rrt(489) * density(45)**2 
  pd(44,45) = pd(44,45) + rrt(489) * density(08) * density(45) * 2.0d0
  pd(45,08) = pd(45,08) - rrt(489) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(489) * density(08) * density(45) * 4.0d0
  pd(07,07) = pd(07,07) - rrt(490) * density(45) 
  pd(07,45) = pd(07,45) - rrt(490) * density(07) 
  pd(41,07) = pd(41,07) + rrt(490) * density(45) 
  pd(41,45) = pd(41,45) + rrt(490) * density(07) 
  pd(45,07) = pd(45,07) - rrt(490) * density(45) 
  pd(45,45) = pd(45,45) - rrt(490) * density(07) 
  pd(06,06) = pd(06,06) - rrt(491) * density(45) 
  pd(06,45) = pd(06,45) - rrt(491) * density(06) 
  pd(42,06) = pd(42,06) + rrt(491) * density(45) 
  pd(42,45) = pd(42,45) + rrt(491) * density(06) 
  pd(45,06) = pd(45,06) - rrt(491) * density(45) 
  pd(45,45) = pd(45,45) - rrt(491) * density(06) 
  pd(02,02) = pd(02,02) - rrt(492) * density(45) 
  pd(02,45) = pd(02,45) - rrt(492) * density(02) 
  pd(43,02) = pd(43,02) + rrt(492) * density(45) 
  pd(43,45) = pd(43,45) + rrt(492) * density(02) 
  pd(45,02) = pd(45,02) - rrt(492) * density(45) 
  pd(45,45) = pd(45,45) - rrt(492) * density(02) 
  pd(04,04) = pd(04,04) - rrt(493) * density(45) 
  pd(04,45) = pd(04,45) - rrt(493) * density(04) 
  pd(44,04) = pd(44,04) + rrt(493) * density(45) 
  pd(44,45) = pd(44,45) + rrt(493) * density(04) 
  pd(45,04) = pd(45,04) - rrt(493) * density(45) 
  pd(45,45) = pd(45,45) - rrt(493) * density(04) 
  pd(02,02) = pd(02,02) - rrt(494) * density(43) 
  pd(02,43) = pd(02,43) - rrt(494) * density(02) 
  pd(03,02) = pd(03,02) + rrt(494) * density(43) 
  pd(03,43) = pd(03,43) + rrt(494) * density(02) 
  pd(43,02) = pd(43,02) - rrt(494) * density(43) 
  pd(43,43) = pd(43,43) - rrt(494) * density(02) 
  pd(45,02) = pd(45,02) + rrt(494) * density(43) 
  pd(45,43) = pd(45,43) + rrt(494) * density(02) 
  pd(04,04) = pd(04,04) - rrt(495) * density(44) 
  pd(04,44) = pd(04,44) - rrt(495) * density(04) 
  pd(05,04) = pd(05,04) + rrt(495) * density(44) 
  pd(05,44) = pd(05,44) + rrt(495) * density(04) 
  pd(44,04) = pd(44,04) - rrt(495) * density(44) 
  pd(44,44) = pd(44,44) - rrt(495) * density(04) 
  pd(45,04) = pd(45,04) + rrt(495) * density(44) 
  pd(45,44) = pd(45,44) + rrt(495) * density(04) 
  pd(14,14) = pd(14,14) - rrt(496) * density(45) 
  pd(14,45) = pd(14,45) - rrt(496) * density(14) 
  pd(43,14) = pd(43,14) + rrt(496) * density(45) 
  pd(43,45) = pd(43,45) + rrt(496) * density(14) 
  pd(45,14) = pd(45,14) - rrt(496) * density(45) 
  pd(45,45) = pd(45,45) - rrt(496) * density(14) 
  pd(13,13) = pd(13,13) - rrt(497) * density(45) 
  pd(13,45) = pd(13,45) - rrt(497) * density(13) 
  pd(43,13) = pd(43,13) + rrt(497) * density(45) 
  pd(43,45) = pd(43,45) + rrt(497) * density(13) 
  pd(45,13) = pd(45,13) - rrt(497) * density(45) 
  pd(45,45) = pd(45,45) - rrt(497) * density(13) 
  pd(03,14) = pd(03,14) + rrt(498) * density(43) 
  pd(03,43) = pd(03,43) + rrt(498) * density(14) 
  pd(14,14) = pd(14,14) - rrt(498) * density(43) 
  pd(14,43) = pd(14,43) - rrt(498) * density(14) 
  pd(43,14) = pd(43,14) - rrt(498) * density(43) 
  pd(43,43) = pd(43,43) - rrt(498) * density(14) 
  pd(45,14) = pd(45,14) + rrt(498) * density(43) 
  pd(45,43) = pd(45,43) + rrt(498) * density(14) 
  pd(03,13) = pd(03,13) + rrt(499) * density(43) 
  pd(03,43) = pd(03,43) + rrt(499) * density(13) 
  pd(13,13) = pd(13,13) - rrt(499) * density(43) 
  pd(13,43) = pd(13,43) - rrt(499) * density(13) 
  pd(43,13) = pd(43,13) - rrt(499) * density(43) 
  pd(43,43) = pd(43,43) - rrt(499) * density(13) 
  pd(45,13) = pd(45,13) + rrt(499) * density(43) 
  pd(45,43) = pd(45,43) + rrt(499) * density(13) 
  pd(08,12) = pd(08,12) + rrt(500) * density(42) 
  pd(08,42) = pd(08,42) + rrt(500) * density(12) 
  pd(12,12) = pd(12,12) - rrt(500) * density(42) 
  pd(12,42) = pd(12,42) - rrt(500) * density(12) 
  pd(42,12) = pd(42,12) - rrt(500) * density(42) 
  pd(42,42) = pd(42,42) - rrt(500) * density(12) 
  pd(45,12) = pd(45,12) + rrt(500) * density(42) 
  pd(45,42) = pd(45,42) + rrt(500) * density(12) 
  pd(15,15) = pd(15,15) - rrt(501) * density(45)**2 
  pd(15,45) = pd(15,45) - rrt(501) * density(15) * density(45) * 2.0d0
  pd(43,15) = pd(43,15) + rrt(501) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(501) * density(15) * density(45) * 4.0d0
  pd(45,15) = pd(45,15) - rrt(501) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(501) * density(15) * density(45) * 4.0d0
  pd(16,16) = pd(16,16) - rrt(502) * density(45)**2 
  pd(16,45) = pd(16,45) - rrt(502) * density(16) * density(45) * 2.0d0
  pd(43,16) = pd(43,16) + rrt(502) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(502) * density(16) * density(45) * 4.0d0
  pd(45,16) = pd(45,16) - rrt(502) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(502) * density(16) * density(45) * 4.0d0
  pd(17,17) = pd(17,17) - rrt(503) * density(45)**2 
  pd(17,45) = pd(17,45) - rrt(503) * density(17) * density(45) * 2.0d0
  pd(43,17) = pd(43,17) + rrt(503) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(503) * density(17) * density(45) * 4.0d0
  pd(45,17) = pd(45,17) - rrt(503) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(503) * density(17) * density(45) * 4.0d0
  pd(18,18) = pd(18,18) - rrt(504) * density(45)**2 
  pd(18,45) = pd(18,45) - rrt(504) * density(18) * density(45) * 2.0d0
  pd(43,18) = pd(43,18) + rrt(504) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(504) * density(18) * density(45) * 4.0d0
  pd(45,18) = pd(45,18) - rrt(504) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(504) * density(18) * density(45) * 4.0d0
  pd(19,19) = pd(19,19) - rrt(505) * density(45)**2 
  pd(19,45) = pd(19,45) - rrt(505) * density(19) * density(45) * 2.0d0
  pd(43,19) = pd(43,19) + rrt(505) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(505) * density(19) * density(45) * 4.0d0
  pd(45,19) = pd(45,19) - rrt(505) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(505) * density(19) * density(45) * 4.0d0
  pd(20,20) = pd(20,20) - rrt(506) * density(45)**2 
  pd(20,45) = pd(20,45) - rrt(506) * density(20) * density(45) * 2.0d0
  pd(43,20) = pd(43,20) + rrt(506) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(506) * density(20) * density(45) * 4.0d0
  pd(45,20) = pd(45,20) - rrt(506) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(506) * density(20) * density(45) * 4.0d0
  pd(21,21) = pd(21,21) - rrt(507) * density(45)**2 
  pd(21,45) = pd(21,45) - rrt(507) * density(21) * density(45) * 2.0d0
  pd(43,21) = pd(43,21) + rrt(507) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(507) * density(21) * density(45) * 4.0d0
  pd(45,21) = pd(45,21) - rrt(507) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(507) * density(21) * density(45) * 4.0d0
  pd(22,22) = pd(22,22) - rrt(508) * density(45)**2 
  pd(22,45) = pd(22,45) - rrt(508) * density(22) * density(45) * 2.0d0
  pd(43,22) = pd(43,22) + rrt(508) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(508) * density(22) * density(45) * 4.0d0
  pd(45,22) = pd(45,22) - rrt(508) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(508) * density(22) * density(45) * 4.0d0
  pd(25,25) = pd(25,25) - rrt(509) * density(45)**2 
  pd(25,45) = pd(25,45) - rrt(509) * density(25) * density(45) * 2.0d0
  pd(43,25) = pd(43,25) + rrt(509) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(509) * density(25) * density(45) * 4.0d0
  pd(45,25) = pd(45,25) - rrt(509) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(509) * density(25) * density(45) * 4.0d0
  pd(23,23) = pd(23,23) - rrt(510) * density(45)**2 
  pd(23,45) = pd(23,45) - rrt(510) * density(23) * density(45) * 2.0d0
  pd(43,23) = pd(43,23) + rrt(510) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(510) * density(23) * density(45) * 4.0d0
  pd(45,23) = pd(45,23) - rrt(510) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(510) * density(23) * density(45) * 4.0d0
  pd(24,24) = pd(24,24) - rrt(511) * density(45)**2 
  pd(24,45) = pd(24,45) - rrt(511) * density(24) * density(45) * 2.0d0
  pd(43,24) = pd(43,24) + rrt(511) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(511) * density(24) * density(45) * 4.0d0
  pd(45,24) = pd(45,24) - rrt(511) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(511) * density(24) * density(45) * 4.0d0
  pd(26,26) = pd(26,26) - rrt(512) * density(45)**2 
  pd(26,45) = pd(26,45) - rrt(512) * density(26) * density(45) * 2.0d0
  pd(43,26) = pd(43,26) + rrt(512) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(512) * density(26) * density(45) * 4.0d0
  pd(45,26) = pd(45,26) - rrt(512) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(512) * density(26) * density(45) * 4.0d0
  pd(03,03) = pd(03,03) - rrt(513) * density(45)**2 
  pd(03,45) = pd(03,45) - rrt(513) * density(03) * density(45) * 2.0d0
  pd(43,03) = pd(43,03) + rrt(513) * density(45)**2 * 2.0d0
  pd(43,45) = pd(43,45) + rrt(513) * density(03) * density(45) * 4.0d0
  pd(45,03) = pd(45,03) - rrt(513) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(513) * density(03) * density(45) * 4.0d0
  pd(09,09) = pd(09,09) - rrt(514) * density(45)**2 
  pd(09,45) = pd(09,45) - rrt(514) * density(09) * density(45) * 2.0d0
  pd(44,09) = pd(44,09) + rrt(514) * density(45)**2 * 2.0d0
  pd(44,45) = pd(44,45) + rrt(514) * density(09) * density(45) * 4.0d0
  pd(45,09) = pd(45,09) - rrt(514) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(514) * density(09) * density(45) * 4.0d0
  pd(10,10) = pd(10,10) - rrt(515) * density(45)**2 
  pd(10,45) = pd(10,45) - rrt(515) * density(10) * density(45) * 2.0d0
  pd(44,10) = pd(44,10) + rrt(515) * density(45)**2 * 2.0d0
  pd(44,45) = pd(44,45) + rrt(515) * density(10) * density(45) * 4.0d0
  pd(45,10) = pd(45,10) - rrt(515) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(515) * density(10) * density(45) * 4.0d0
  pd(11,11) = pd(11,11) - rrt(516) * density(45)**2 
  pd(11,45) = pd(11,45) - rrt(516) * density(11) * density(45) * 2.0d0
  pd(44,11) = pd(44,11) + rrt(516) * density(45)**2 * 2.0d0
  pd(44,45) = pd(44,45) + rrt(516) * density(11) * density(45) * 4.0d0
  pd(45,11) = pd(45,11) - rrt(516) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(516) * density(11) * density(45) * 4.0d0
  pd(12,12) = pd(12,12) - rrt(517) * density(45)**2 
  pd(12,45) = pd(12,45) - rrt(517) * density(12) * density(45) * 2.0d0
  pd(44,12) = pd(44,12) + rrt(517) * density(45)**2 * 2.0d0
  pd(44,45) = pd(44,45) + rrt(517) * density(12) * density(45) * 4.0d0
  pd(45,12) = pd(45,12) - rrt(517) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(517) * density(12) * density(45) * 4.0d0
  pd(05,05) = pd(05,05) - rrt(518) * density(45)**2 
  pd(05,45) = pd(05,45) - rrt(518) * density(05) * density(45) * 2.0d0
  pd(44,05) = pd(44,05) + rrt(518) * density(45)**2 * 2.0d0
  pd(44,45) = pd(44,45) + rrt(518) * density(05) * density(45) * 4.0d0
  pd(45,05) = pd(45,05) - rrt(518) * density(45)**2 * 2.0d0
  pd(45,45) = pd(45,45) - rrt(518) * density(05) * density(45) * 4.0d0
  if( ldensity_constant ) then
    do i = 1, species_max
      if( density_constant(i) ) pd(i,:) = 0.0d0
    enddo
  endif
  if( lgas_heating ) then
    pd(46,1) = eV_to_K * ZDPlasKin_cfg(11)
    pd(46,:) = pd(46,:) * ZDPlasKin_cfg(13)
  endif
  return
end subroutine ZDPlasKin_jex
end module ZDPlasKin
!-----------------------------------------------------------------------------------------------------------------------------------
!
! reaction constant rates
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_reac_rates(Time)
  use ZDPlasKin, only : ZDPlasKin_bolsig_rates, bolsig_rates, bolsig_pointer, ZDPlasKin_cfg, ZDPlasKin_get_density_total, &
                        lreaction_block, reaction_scale, rrt
  implicit none
  double precision, intent(in) :: Time
  double precision :: Tgas
  double precision :: EN
  double precision :: Te
  double precision :: ANY_NEUTRAL
  DOUBLE PRECISION :: TEE
  DOUBLE PRECISION CAT_SWITCH
  COMMON /CAT_SWITCH_BLK/ CAT_SWITCH
  DOUBLE PRECISION PLASMA_SURFACE_SWITCH
  COMMON /PLASMA_SURFACE_SWITCH_BLK/ PLASMA_SURFACE_SWITCH
  DOUBLE PRECISION :: DTION, TIONN, TIONN2, TIONN3, TIONN4, TEFFN, TEFFN2, TEFFN3, TEFFN4 ! K
  DOUBLE PRECISION :: QVIBN2 , QVIBH2 !K
  DOUBLE PRECISION , PARAMETER :: ENERGY_VIBN2=0.29D0*11605.0D0, ENERGY_VIBH2=0.516D0*11605.0D0 !K
  DOUBLE PRECISION:: KVT10_N2N2, KVT10_N2H2, KVT10_N2N, KVT10_N2H, KVT10_H2H, KVT10_H2H2,KVT10_H2N2 !CM3.S-1
  DOUBLE PRECISION :: KVV10_N2N2, KVV10_H2H2, KVV10_N2H2, KVV11_N2H2 !CM3.S-1
  call ZDPlasKin_bolsig_rates()
  Tgas = ZDPlasKin_cfg(1)
  EN  = ZDPlasKin_cfg(3)
  Te  = ZDPlasKin_cfg(4)
  call ZDPlasKin_get_density_total(ALL_NEUTRAL=ANY_NEUTRAL)
  TEE=TE/11605.0D0
  DTION = 2.0D0 / ( 3.0D0 * 1.3807D-16 ) * 1.6605D-24 * ( 1.0D-17 * EN )**2
  TIONN = TGAS + DTION * 14.0D0 * 8.0D19**2
  TIONN2 = TGAS + DTION * 28.0D0 * 4.1D19**2
  TIONN3 = TGAS + DTION * 42.0D0 * 6.1D19**2
  TIONN4 = TGAS + DTION * 56.0D0 * 7.0D19**2
  TEFFN = ( TIONN + 0.5D0 * TGAS ) / ( 1.0D0 + 0.5D0 )
  TEFFN2 = ( TIONN2 + 1.0D0 * TGAS ) / ( 1.0D0 + 1.0D0 )
  TEFFN3 = ( TIONN3 + 1.5D0 * TGAS ) / ( 1.0D0 + 1.5D0 )
  TEFFN4 = ( TIONN4 + 2.0D0 * TGAS ) / ( 1.0D0 + 2.0D0 )
  QVIBN2=EXP(-ENERGY_VIBN2/TGAS)
  QVIBH2=EXP(-ENERGY_VIBH2/TGAS)
  KVT10_N2N2 = 7.80D-12*TGAS*EXP(-218.0D0/TGAS**(1.0D0/3.0D0)+690.0D0/TGAS)/(1.0D0-QVIBN2)
  KVT10_N2H2 = 4.90D-12*TGAS*EXP(-167.1D0/TGAS**(1.0D0/3.0D0)+394.0D0/TGAS**(2.0D0/3.0D0))/(1.0D0-QVIBN2)
  KVT10_N2N = 4.00D-10*(TGAS/300.0D0)**0.5D0
  KVT10_N2H = 4.00D-10*(TGAS/300.0D0)**0.5D0
  KVT10_H2H2 = 7.47D-12*TGAS**0.5*EXP(-93.87D0/TGAS**(1.0D0/3.0D0))/(1.0D0-QVIBH2)
  KVT10_H2N2 = 4.66D-08*EXP(-227.0D0/TGAS**(1.0D0/3.0D0)+529.0D0/TGAS**(2.0D0/3.0D0))
  KVT10_H2H = 2.40D-08*EXP(-162.6/TGAS**(1.0D0/3.0D0))
  KVV10_N2N2 = 2.50D-14*(TGAS/300.0D0)**1.5D0
  KVV10_H2H2 = 4.23D-15*(300.0D0/TGAS)**(1.0D0/3.0D0)
  KVV10_N2H2 = 1.90D-13*(TGAS/300.0D0)**1.5D0
  KVV11_N2H2 = 2.40D-15*(TGAS/300.0D0)**1.5D0
  rrt(001) = bolsig_rates(bolsig_pointer(1))
  rrt(002) = bolsig_rates(bolsig_pointer(2))
  rrt(003) = bolsig_rates(bolsig_pointer(3))
  rrt(004) = bolsig_rates(bolsig_pointer(4))
  rrt(005) = bolsig_rates(bolsig_pointer(5))
  rrt(006) = bolsig_rates(bolsig_pointer(6))
  rrt(007) = bolsig_rates(bolsig_pointer(7))
  rrt(008) = bolsig_rates(bolsig_pointer(8))
  rrt(009) = bolsig_rates(bolsig_pointer(9))
  rrt(010) = bolsig_rates(bolsig_pointer(10))
  rrt(011) = bolsig_rates(bolsig_pointer(11))
  rrt(012) = bolsig_rates(bolsig_pointer(12))
  rrt(013) = bolsig_rates(bolsig_pointer(13))
  rrt(014) = bolsig_rates(bolsig_pointer(14))
  rrt(015) = bolsig_rates(bolsig_pointer(15))
  rrt(016) = bolsig_rates(bolsig_pointer(16))
  rrt(017) = bolsig_rates(bolsig_pointer(17))
  rrt(018) = bolsig_rates(bolsig_pointer(18))
  rrt(019) = bolsig_rates(bolsig_pointer(19))
  rrt(020) = bolsig_rates(bolsig_pointer(20))
  rrt(021) = bolsig_rates(bolsig_pointer(21))
  rrt(022) = bolsig_rates(bolsig_pointer(22))
  rrt(023) = bolsig_rates(bolsig_pointer(23))
  rrt(024) = bolsig_rates(bolsig_pointer(24))
  rrt(025) = bolsig_rates(bolsig_pointer(25))
  rrt(026) = bolsig_rates(bolsig_pointer(26))
  rrt(027) = bolsig_rates(bolsig_pointer(27))
  rrt(028) = bolsig_rates(bolsig_pointer(28))
  rrt(029) = bolsig_rates(bolsig_pointer(29))
  rrt(030) = bolsig_rates(bolsig_pointer(30))
  rrt(031) = bolsig_rates(bolsig_pointer(31))
  rrt(032) = bolsig_rates(bolsig_pointer(32))
  rrt(033) = bolsig_rates(bolsig_pointer(33))
  rrt(034) = bolsig_rates(bolsig_pointer(34))
  rrt(035) = bolsig_rates(bolsig_pointer(35))
  rrt(036) = bolsig_rates(bolsig_pointer(36))
  rrt(037) = bolsig_rates(bolsig_pointer(37))
  rrt(038) = bolsig_rates(bolsig_pointer(38))
  rrt(039) = bolsig_rates(bolsig_pointer(39))
  rrt(040) = bolsig_rates(bolsig_pointer(40))
  rrt(041) = bolsig_rates(bolsig_pointer(41))
  rrt(042) = bolsig_rates(bolsig_pointer(42))
  rrt(043) = bolsig_rates(bolsig_pointer(43))
  rrt(044) = bolsig_rates(bolsig_pointer(44))
  rrt(045) = bolsig_rates(bolsig_pointer(45))
  rrt(046) = bolsig_rates(bolsig_pointer(46))
  rrt(047) = 5.0D-8*TEE**0.5*EXP(-8.6/TEE)
  rrt(048) = bolsig_rates(bolsig_pointer(47))
  rrt(049) = bolsig_rates(bolsig_pointer(48))
  rrt(050) = bolsig_rates(bolsig_pointer(49))
  rrt(051) = bolsig_rates(bolsig_pointer(50))
  rrt(052) = 5.0D-8*TEE**0.5*EXP(-7.6/TEE)
  rrt(053) = rrt(52)
  rrt(054) = bolsig_rates(bolsig_pointer(51))
  rrt(055) = bolsig_rates(bolsig_pointer(52))
  rrt(056) = bolsig_rates(bolsig_pointer(53))
  rrt(057) = bolsig_rates(bolsig_pointer(54))
  rrt(058) = bolsig_rates(bolsig_pointer(55))
  rrt(059) = bolsig_rates(bolsig_pointer(56))
  rrt(060) = bolsig_rates(bolsig_pointer(57))
  rrt(061) = bolsig_rates(bolsig_pointer(58))
  rrt(062) = bolsig_rates(bolsig_pointer(59))
  rrt(063) = 9.0D-8*(300D0/TE)**0.39
  rrt(064) = 8.1D-8*(300D0/TE)**0.39
  rrt(065) = 9.0D-9*(300D0/TE)**0.39
  rrt(066) = 2.0D-7*(300D0/TE)**0.5
  rrt(067) = 6.91D-8*TEE**(-0.5)
  rrt(068) = rrt(67)
  rrt(069) = 2.3D-6*(300D0/TEE)**0.53
  rrt(070) = 3.13D-7*TEE**(-0.41)
  rrt(071) = 7.51D-9-1.12D-9*TEE+1.03D-10*TEE**2-4.15D-12*TEE**3+5.86D-14*TEE**4
  rrt(072) = 4.2D-9+1.51D-9*TEE-1.9D-10*TEE**2+6.6D-12*TEE**3+1.21D-13*TEE**4-1.15D-14*TEE**5+1.78D-16*TEE**6
  rrt(073) = rrt(72)
  rrt(074) = 4.30D-8*(0.026/TEE)**0.5
  rrt(075) = 1.02D-7*(0.026/TEE)**0.4
  rrt(076) = 1.98D-7*(0.026/TEE)**0.4
  rrt(077) = 1.55D-7*(0.026/TEE)**0.5
  rrt(078) = rrt(77)
  rrt(079) = 1.23D-7*(0.026/TEE)**0.605
  rrt(080) = 8.01D-7*(0.026/TEE)**0.605
  rrt(081) = 4.72D-08*(300.0D0/TE)**0.60
  rrt(082) = 7.10D-7*(0.026/TEE)**0.72
  rrt(083) = 7.0D-20*(300D0/TE)**4.5
  rrt(084) = 6.0D-27*(300D0/TE)**1.5*ANY_NEUTRAL
  rrt(085) = 1.0D-19*(300D0/TE)**4.5
  rrt(086) = 2.49D-29*TEE**(-1.5)*ANY_NEUTRAL
  rrt(087) = 4.70D-10
  rrt(088) = 1.67D-9
  rrt(089) = 2.12D-10
  rrt(090) = 5.00D-10
  rrt(091) = 7.20D-13*(TGAS/300)**2.2
  rrt(092) = 3.00D-10
  rrt(093) = 2.00D-9
  rrt(094) = 1.95D-9
  rrt(095) = 6.60D-11
  rrt(096) = 1.00D-11
  rrt(097) = 2.10D-16*EXP(TGAS/121.0D0)
  rrt(098) = 5.20D-9
  rrt(099) = 2.10D-09*(300.0D0/TGAS)**0.5
  rrt(100) = 2.90D-09*(300.0D0/TGAS)**0.5
  rrt(101) = 1.0D-34*ANY_NEUTRAL
  rrt(102) = 1.0D-10*EXP(-21200.D0/TGAS)
  rrt(103) = 6.40D-10
  rrt(104) = 2.00D-9
  rrt(105) = 5.70D-9
  rrt(106) = 2.00D-9
  rrt(107) = 1.05D-9
  rrt(108) = 1.85D-10
  rrt(109) = 1.80D-9
  rrt(110) = 6.00D-10
  rrt(111) = 6.5D-10
  rrt(112) = 1.15D-9
  rrt(113) = 1.15D-9
  rrt(114) = 1.95D-10
  rrt(115) = 2.10D-9
  rrt(116) = 2.30D-9
  rrt(117) = 8.37D-4*(298/TGAS)**3.50*EXP(-113710.0D0/TGAS)*ANY_NEUTRAL
  rrt(118) = 5.27D-10*(298/TGAS)**0.5*EXP(-74453.0D0/TGAS)
  rrt(119) = 1.00D-08*EXP(-84100.0D0/TGAS)
  rrt(120) = 2.40D-14*ANY_NEUTRAL
  rrt(121) = 2.30D-14*EXP(-510/TGAS)
  rrt(122) = 2.30D-12
  rrt(123) = 1.10D-10
  rrt(124) = 2.00D-18
  rrt(125) = 1.80D-12
  rrt(126) = 2.50D-14
  rrt(127) = 2.60D-11
  rrt(128) = 1.90D-13
  rrt(129) = 1.50D-11
  rrt(130) = 2.00D-11
  rrt(131) = 3.70D-16
  rrt(132) = 5.0D-13
  rrt(133) = 1.0D-11
  rrt(134) = 1.41D-09/TGAS**0.09*EXP(-73558.2D0/TGAS)
  rrt(135) = 1.00D-11*EXP(-30500.0D0/TGAS)
  rrt(136) = 4.00D-12
  rrt(137) = 2.00D-12
  rrt(138) = 4.00D-11*(300/TGAS)**(2.0D0/3.0D0)
  rrt(139) = 3.00D-16
  rrt(140) = 3.00D-10
  rrt(141) = 1.50D-10
  rrt(142) = 2.00D-12
  rrt(143) = 5.00D-11
  rrt(144) = 2.00D-10*EXP(-3500.0D0/TGAS)
  rrt(145) = 1.60D-10
  rrt(146) = 1.0D-12
  rrt(147) = 4.0D-12
  rrt(148) = 3.00D-11
  rrt(149) = 3.00D-11
  rrt(150) = 3.00D-11
  rrt(151) = 3.00D-11
  rrt(152) = 8.50D-11
  rrt(153) = rrt(134)
  rrt(154) = 2.50D-11
  rrt(155) = 2.00D-12
  rrt(156) = 3.00D-11
  rrt(157) = 3.00D-11
  rrt(158) = 3.00D-11
  rrt(159) = 3.00D-11
  rrt(160) = rrt(134)
  rrt(161) = 3.30D-11
  rrt(162) = 1.00D-10
  rrt(163) = 3.30D-11*EXP(-42700.0D0/TGAS)
  rrt(164) = 4.60D-10
  rrt(165) = 1.00D-11
  rrt(166) = 3.30D-11
  rrt(167) = 4.60D-10*EXP(-28900.0D0/TGAS)
  rrt(168) = 5.00D-11
  rrt(169) = 3.30D-11
  rrt(170) = rrt(134)
  rrt(171) = 1.20D-10
  rrt(172) = 1.20D-10
  rrt(173) = 4.02D-10*(298.0D0/TGAS)**0.2*EXP(-27303.0D0/TGAS)
  rrt(174) = 5.00D-11
  rrt(175) = 4.00D-10*(TGAS/300.0D0)**0.5
  rrt(176) = 3.90D-10*EXP(-10882.4D0/TGAS)
  rrt(177) = 3.90D-10*EXP(-6293.2D0/TGAS)
  rrt(178) = 3.90D-10*EXP(-1552.3D0/TGAS)
  rrt(179) = 2.70D-11*EXP(-67410.0D0/TGAS)
  rrt(180) = 5.40D-11*EXP(-165.0D0/TGAS)
  rrt(181) = 6.60D-11*EXP(-1840/TGAS)
  rrt(182) = 8.40D-14*(TGAS/300)**4.1*EXP(-4760/TGAS)
  rrt(183) = 5.40D-11*EXP(-6492.0D0/TGAS)
  rrt(184) = 3.50D-11*EXP(-7758.0D0/TGAS)
  rrt(185) = 2.54D-8*(298.0D0/TGAS)**0.1*EXP(-52561.0D0/TGAS)
  rrt(186) = 2.61D-8*(298.0D0/TGAS)**1.40*EXP(-52561.0D0/TGAS)
  rrt(187) = 2.61D-8*(298.0D0/TGAS)**0.7*EXP(-52561.0D0/TGAS)
  rrt(188) = 1.70D-12*(TGAS/300.0D0)**1.5
  rrt(189) = 1.66D-12
  rrt(190) = 5.00D-14*(TGAS/300.0D0)
  rrt(191) = 8.50D-11
  rrt(192) = 2.99D-10*EXP(-37647.0D0/TGAS)*ANY_NEUTRAL
  rrt(193) = 2.99D-13*EXP(-7600.0D0/TGAS)*2
  rrt(194) = 5.07D-15*(298.0D0/TGAS)**3.53*EXP(-278.0D0/TGAS)
  rrt(195) = 1.99D-9*EXP(-38248.0D0/TGAS)*ANY_NEUTRAL
  rrt(196) = 2.20D-11*(TGAS/300.0D0)**0.5*EXP(-6597.5D0/TGAS)
  rrt(197) = 2.20D-11*(TGAS/300.0D0)**0.5*EXP(-4087.1D0/TGAS)
  rrt(198) = 2.20D-11*(TGAS/300.0D0)**0.5*EXP(-1493.6D0/TGAS)
  rrt(199) = 2.33D-14*(298.0D0/TGAS)**3.41*EXP(-7350.0D0/TGAS)
  rrt(200) = 4.17D-8*EXP(-47149.0D0/TGAS)*ANY_NEUTRAL
  rrt(201) = 1.05D-9*EXP(-47029.0D0/TGAS)*ANY_NEUTRAL
  rrt(202) = 1.38D-33*EXP(502.978D0/TGAS)*ANY_NEUTRAL
  rrt(203) = 1.0D-32
  rrt(204) = (1/380)*1.0D-32
  rrt(205) = 2.40D-33
  rrt(206) = (1/380)*2.40D-33
  rrt(207) = 1.40D-32
  rrt(208) = (1/380)*1.40D-32
  rrt(209) = (1/380)*8.3D-34*EXP(500.0D0/TGAS)
  rrt(210) = 1.70D-33
  rrt(211) = (1/380)*1.70D-33
  rrt(212) = (1/380)*1.0D-34*1.0D0
  rrt(213) = rrt(212)
  rrt(214) = (1/380)*8.8D-33*(300.0D0/TGAS)**0.6
  rrt(215) = (1/380)*8.3D-33*(300.0D0/TGAS)
  rrt(216) = (1/380)*1.0D-33*1.0D0
  rrt(217) = rrt(216)
  rrt(218) = (1/380)*1.0D-32*1.0D0
  rrt(219) = rrt(218)
  rrt(220) = (1/380)*5.5D-30*1.0D0
  rrt(221) = rrt(220)
  rrt(222) = (1/380)*2.50D-35*(TGAS/300.0D0)*EXP(1700.0D0/TGAS)
  rrt(223) = rrt(222)
  rrt(224) = 5.00D-1
  rrt(225) = 1.34D5
  rrt(226) = 1.00D2
  rrt(227) = 2.45D7
  rrt(228) = 1.58D-01
  rrt(229) = 2.04D-05
  rrt(230) = 9.00D-02
  rrt(231) = 9.00D-30*EXP(400.0D0/TGAS)
  rrt(232) = 5.20D-29*(300.0D0/TGAS)**2.2
  rrt(233) = 1.00D-29
  rrt(234) = 1.70D-29*(300.0D0/TGAS)**2.1
  rrt(235) = 2.00D-7*(300.0D0/TGAS)
  rrt(236) = rrt(235)
  rrt(237) = rrt(235)
  rrt(238) = rrt(235)
  rrt(239) = rrt(235)
  rrt(240) = 1.8D-9
  rrt(241) = 6.0D-15*(TGAS/300.0)**3.5
  rrt(242) = 7.51D-08*(300.0D0/TGAS)**0.50
  rrt(243) = rrt(242)
  rrt(244) = 3.46D-16*TE**0.5
  rrt(245) = 2.17D-10/TE**0.2*EXP(-0.2D0/TE)
  rrt(246) = 7.51D-8*(300.0D0/TGAS)**0.5
  rrt(247) = rrt(246)
  rrt(248) = rrt(246)
  rrt(249) = (1/380)*2.00D-25*(300.0D0/TGAS)**2.5
  rrt(250) = rrt(249)
  rrt(251) = rrt(249)
  rrt(252) = rrt(249)
  rrt(253) = rrt(249)
  rrt(254) = rrt(249)
  rrt(255) = rrt(249)
  rrt(256) = rrt(249)
  rrt(257) = rrt(249)
  rrt(258) = rrt(249)
  rrt(259) = rrt(249)
  rrt(260) = rrt(249)
  rrt(261) = rrt(249)
  rrt(262) = rrt(249)
  rrt(263) = rrt(249)
  rrt(264) = rrt(249)
  rrt(265) = rrt(249)
  rrt(266) = rrt(249)
  rrt(267) = rrt(249)
  rrt(268) = rrt(249)
  rrt(269) = KVT10_N2N*EXP(-7061.26D0/TGAS)
  rrt(270) = KVT10_N2N*EXP(-6834.95D0/TGAS)
  rrt(271) = KVT10_N2N*EXP(-6616.19D0/TGAS)
  rrt(272) = KVT10_N2N*EXP(-6397.44D0/TGAS)
  rrt(273) = KVT10_N2N*EXP(-6171.14D0/TGAS)
  rrt(274) = KVT10_N2N*EXP(-5952.39D0/TGAS)
  rrt(275) = KVT10_N2N*EXP(-5726.09D0/TGAS)
  rrt(276) = KVT10_N2N*EXP(-5507.34D0/TGAS)
  rrt(277) = KVT10_N2N2
  rrt(278) = KVT10_N2N2*2.01*EXP(0.86D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(279) = KVT10_N2N2*3.04*EXP(1.72D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(280) = KVT10_N2N2*4.08*EXP(2.59D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(281) = KVT10_N2N2*5.13*EXP(3.45D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(282) = KVT10_N2N2*6.19*EXP(4.31D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(283) = KVT10_N2N2*7.27*EXP(5.17D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(284) = KVT10_N2N2*8.36*EXP(6.03D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(285) = KVT10_N2H2
  rrt(286) = KVT10_N2H2*2.01*EXP(1.73D0*(1.87/TGAS)**0.5D0)
  rrt(287) = KVT10_N2H2*3.04*EXP(3.45D0*(1.87/TGAS)**0.5D0)
  rrt(288) = KVT10_N2H2*4.08*EXP(5.18D0*(1.87/TGAS)**0.5D0)
  rrt(289) = KVT10_N2H2*5.13*EXP(6.90D0*(1.87/TGAS)**0.5D0)
  rrt(290) = KVT10_N2H2*6.19*EXP(8.63D0*(1.87/TGAS)**0.5D0)
  rrt(291) = KVT10_N2H2*7.27*EXP(10.4D0*(1.87/TGAS)**0.5D0)
  rrt(292) = KVT10_N2H2*8.36*EXP(12.1D0*(1.87/TGAS)**0.5D0)
  rrt(293) = KVT10_N2H*EXP(-7146.63D0/TGAS)
  rrt(294) = KVT10_N2H*EXP(-6781.07D0/TGAS)
  rrt(295) = KVT10_N2H*EXP(-6427.70D0/TGAS)
  rrt(296) = KVT10_N2H*EXP(-6074.33D0/TGAS)
  rrt(297) = KVT10_N2H*EXP(-5708.77D0/TGAS)
  rrt(298) = KVT10_N2H*EXP(-5355.40D0/TGAS)
  rrt(299) = KVT10_N2H*EXP(-4989.84D0/TGAS)
  rrt(300) = KVT10_N2H*EXP(-4636.47D0/TGAS)
  rrt(301) = KVT10_H2H2
  rrt(302) = KVT10_H2H2*2.06*EXP(14.91*(1.0D0/TGAS)**0.5)
  rrt(303) = KVT10_H2H2*3.18*EXP(29.82*(1.0D0/TGAS)**0.5)
  rrt(304) = KVT10_H2N2
  rrt(305) = KVT10_H2N2*2.06*EXP(14.91*(1.87D0/TGAS)**0.5)
  rrt(306) = KVT10_H2N2*3.18*EXP(29.82*(1.87D0/TGAS)**0.5)
  rrt(307) = KVT10_H2H
  rrt(308) = KVT10_H2H*2.06*EXP(14.91*(6.67D-1/TGAS)**0.5)
  rrt(309) = KVT10_H2H*3.18*EXP(29.82*(6.67D-1/TGAS)**0.5)
  rrt(310) = KVV10_N2N2*2.01*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(311) = KVV10_N2N2*3.04*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(312) = KVV10_N2N2*4.08*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(313) = KVV10_N2N2*5.13*EXP(6.90D0*(14.0D0/TGAS)**0.5)
  rrt(314) = KVV10_N2N2*6.19*EXP(8.63D0*(14.0D0/TGAS)**0.5)
  rrt(315) = KVV10_N2N2*7.27*EXP(10.4D0*(14.0D0/TGAS)**0.5)
  rrt(316) = KVV10_N2N2*8.36*EXP(12.1D0*(14.0D0/TGAS)**0.5)
  rrt(317) = rrt(310)
  rrt(318) = KVV10_N2N2*6.11*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(319) = KVV10_N2N2*8.20*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(320) = KVV10_N2N2*10.3*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(321) = KVV10_N2N2*12.5*EXP(6.90D0*(14.0D0/TGAS)**0.5)
  rrt(322) = KVV10_N2N2*14.6*EXP(8.63D0*(14.0D0/TGAS)**0.5)
  rrt(323) = KVV10_N2N2*16.8*EXP(10.4D0*(14.0D0/TGAS)**0.5)
  rrt(324) = rrt(311)
  rrt(325) = rrt(318)
  rrt(326) = KVV10_N2N2*12.4*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(327) = KVV10_N2N2*15.6*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(328) = KVV10_N2N2*18.8*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(329) = KVV10_N2N2*22.1*EXP(6.90D0*(14.0D0/TGAS)**0.5)
  rrt(330) = KVV10_N2N2*25.4*EXP(8.63D0*(14.0D0/TGAS)**0.5)
  rrt(331) = rrt(312)
  rrt(332) = rrt(319)
  rrt(333) = rrt(326)
  rrt(334) = KVV10_N2N2*20.9*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(335) = KVV10_N2N2*25.2*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(336) = KVV10_N2N2*29.6*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(337) = KVV10_N2N2*34.1*EXP(6.90D0*(14.0D0/TGAS)**0.5)
  rrt(338) = rrt(313)
  rrt(339) = rrt(320)
  rrt(340) = rrt(327)
  rrt(341) = rrt(334)
  rrt(342) = KVV10_N2N2*31.7*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(343) = KVV10_N2N2*37.3*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(344) = KVV10_N2N2*42.9*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(345) = rrt(314)
  rrt(346) = rrt(321)
  rrt(347) = rrt(328)
  rrt(348) = rrt(335)
  rrt(349) = rrt(342)
  rrt(350) = KVV10_N2N2*45.0*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(351) = KVV10_N2N2*51.8*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(352) = rrt(315)
  rrt(353) = rrt(322)
  rrt(354) = rrt(329)
  rrt(355) = rrt(336)
  rrt(356) = rrt(343)
  rrt(357) = rrt(350)
  rrt(358) = KVV10_N2N2*60.8*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(359) = rrt(316)
  rrt(360) = rrt(323)
  rrt(361) = rrt(330)
  rrt(362) = rrt(337)
  rrt(363) = rrt(344)
  rrt(364) = rrt(351)
  rrt(365) = rrt(358)
  rrt(366) = KVV10_H2H2*2.06*EXP(0.21*(TGAS/300.0D0)**0.5)
  rrt(367) = KVV10_H2H2*3.18*EXP(0.42*(TGAS/300.0D0)**0.5)
  rrt(368) = KVV10_H2H2*2.06*EXP(0.21*(TGAS/300.0D0)**0.5)*EXP(0.236*(TGAS/300.0D0)**0.25-0.0572*(300.0D0/TGAS)**(1.0D0/3.0D0))
  rrt(369) = KVV10_H2H2*6.55*EXP(0.21*(TGAS/300.0D0)**0.5)
  rrt(370) = KVV10_H2H2*3.18*EXP(0.42*(TGAS/300.0D0)**0.5)*EXP(2*0.236*(TGAS/300.0D0)**0.25-4*0.0572*(300.0D0/TGAS)**(1.0D0/3.0D0))
  rrt(371) = KVV10_H2H2*6.55*EXP(0.21*(TGAS/300.0D0)**0.5)*EXP(0.236*(TGAS/300.0D0)**0.25-0.0572*(300.0D0/TGAS)**(1.0D0/3.0D0))
  rrt(372) = KVV10_N2H2*1.00*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(373) = KVV10_N2H2*2.01*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)
  rrt(374) = KVV10_N2H2*3.04*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(375) = KVV10_N2H2*4.07*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(376) = KVV10_N2H2*5.12*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)
  rrt(377) = KVV10_N2H2*6.18*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(378) = KVV10_N2H2*7.25*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)
  rrt(379) = KVV10_N2H2*8.34*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(380) = KVV10_N2H2*2.06*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(381) = KVV10_N2H2*4.14*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)
  rrt(382) = KVV10_N2H2*6.25*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(383) = KVV10_N2H2*8.38*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(384) = KVV10_N2H2*10.5*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)
  rrt(385) = KVV10_N2H2*12.7*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(386) = KVV10_N2H2*14.9*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)
  rrt(387) = KVV10_N2H2*17.2*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(388) = KVV10_N2H2*3.18*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(389) = KVV10_N2H2*6.39*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)
  rrt(390) = KVV10_N2H2*9.64*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(391) = KVV10_N2H2*12.9*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(392) = KVV10_N2H2*16.3*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)
  rrt(393) = KVV10_N2H2*19.6*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(394) = KVV10_N2H2*23.0*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)
  rrt(395) = KVV10_N2H2*26.5*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(396) = KVV10_N2H2*1.00*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(397) = KVV10_N2H2*2.01*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)*EXP(-2506.7/TGAS)
  rrt(398) = KVV10_N2H2*3.04*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(399) = KVV10_N2H2*4.07*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(400) = KVV10_N2H2*5.12*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)*EXP(-2506.7/TGAS)
  rrt(401) = KVV10_N2H2*6.18*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(402) = KVV10_N2H2*7.25*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)*EXP(-2506.7/TGAS)
  rrt(403) = KVV10_N2H2*8.34*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(404) = KVV10_N2H2*2.06*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(405) = KVV10_N2H2*4.14*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)*EXP(-2135.3/TGAS)
  rrt(406) = KVV10_N2H2*6.25*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(407) = KVV10_N2H2*8.38*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(408) = KVV10_N2H2*10.5*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)*EXP(-2135.3/TGAS)
  rrt(409) = KVV10_N2H2*12.7*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(410) = KVV10_N2H2*14.9*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)*EXP(-2135.3/TGAS)
  rrt(411) = KVV10_N2H2*17.2*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(412) = KVV10_N2H2*3.18*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.1/TGAS)
  rrt(413) = KVV10_N2H2*6.39*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)*EXP(-2321.0/TGAS)
  rrt(414) = KVV10_N2H2*9.64*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.0/TGAS)
  rrt(415) = KVV10_N2H2*12.9*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.0/TGAS)
  rrt(416) = KVV10_N2H2*16.3*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)*EXP(-2321.0/TGAS)
  rrt(417) = KVV10_N2H2*19.6*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.1/TGAS)
  rrt(418) = KVV10_N2H2*23.0*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)*EXP(-2321.0/TGAS)
  rrt(419) = KVV10_N2H2*26.5*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.1/TGAS)
  rrt(420) = KVV11_N2H2*1.00*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(421) = KVV11_N2H2*3.03*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(422) = KVV11_N2H2*6.13*(1.5-0.5*EXP(-32.0/TGAS**0.5))*EXP(-32.0/TGAS**0.5)
  rrt(423) = KVV11_N2H2*10.3*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(424) = KVV11_N2H2*15.7*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(425) = KVV11_N2H2*22.2*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(426) = KVV11_N2H2*29.9*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(427) = KVV11_N2H2*2.06*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(428) = KVV11_N2H2*6.24*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(429) = KVV11_N2H2*12.6*(1.5-0.5*EXP(-48.0/TGAS**0.5))*EXP(-48.0/TGAS**0.5)
  rrt(430) = KVV11_N2H2*21.3*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(431) = KVV11_N2H2*32.2*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(432) = KVV11_N2H2*45.7*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(433) = KVV11_N2H2*61.6*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(434) = KVV11_N2H2*3.18*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(435) = KVV11_N2H2*9.62*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(436) = KVV11_N2H2*19.5*(1.5-0.5*EXP(-40.0/TGAS**0.5))*EXP(-40.0/TGAS**0.5)
  rrt(437) = KVV11_N2H2*32.8*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(438) = KVV11_N2H2*49.7*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(439) = KVV11_N2H2*70.4*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(440) = KVV11_N2H2*95.0*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(441) = KVV11_N2H2*1.00*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(442) = KVV11_N2H2*3.03*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(443) = KVV11_N2H2*6.13*(1.5-0.5*EXP(-32.0/TGAS**0.5))*EXP(-32.0/TGAS**0.5)*EXP(742.7/TGAS)
  rrt(444) = KVV11_N2H2*10.3*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(445) = KVV11_N2H2*15.7*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(446) = KVV11_N2H2*22.2*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(447) = KVV11_N2H2*29.9*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(448) = KVV11_N2H2*2.06*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(449) = KVV11_N2H2*6.24*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(450) = KVV11_N2H2*12.6*(1.5-0.5*EXP(-48.0/TGAS**0.5))*EXP(-48.0/TGAS**0.5)*EXP(1114.1/TGAS)
  rrt(451) = KVV11_N2H2*21.3*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(452) = KVV11_N2H2*32.2*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(453) = KVV11_N2H2*45.7*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(454) = KVV11_N2H2*61.6*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(455) = KVV11_N2H2*3.18*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(456) = KVV11_N2H2*9.62*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(457) = KVV11_N2H2*19.5*(1.5-0.5*EXP(-40.0/TGAS**0.5))*EXP(-40.0/TGAS**0.5)*EXP(928.4/TGAS)
  rrt(458) = KVV11_N2H2*32.8*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(459) = KVV11_N2H2*49.7*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(460) = KVV11_N2H2*70.4*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(461) = KVV11_N2H2*95.0*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(462) = 1.69D1
  rrt(463) = 1.69D1
  rrt(464) = 1.69D1
  rrt(465) = 1.69D1
  rrt(466) = 1.69D1
  rrt(467) = 1.69D1
  rrt(468) = 1.69D1
  rrt(469) = 1.69D1
  rrt(470) = 7.61D0
  rrt(471) = 7.61D0
  rrt(472) = 7.61D0
  rrt(473) = 7.61D0
  rrt(474) = 7.61D0
  rrt(475) = 7.61D0
  rrt(476) = 7.61D0
  rrt(477) = 7.61D0
  rrt(478) = 6.33D0
  rrt(479) = 6.33D0
  rrt(480) = 6.33D0
  rrt(481) = 27.8
  rrt(482) = 2.972365D-17*CAT_SWITCH
  rrt(483) = 5.791000D11*(TGAS/300.D0)**(-0.161D0)*EXP(-7820.786D0/TGAS)*CAT_SWITCH
  rrt(484) = 2.955760D-04*(TGAS/300.D0)**(0.161D0)*EXP(-11017.841D0/TGAS)*CAT_SWITCH
  rrt(485) = 8.853994D-05*(TGAS/300.D0)**(0.161D0)*EXP(-13221.389D0/TGAS)*CAT_SWITCH
  rrt(486) = 1.025715D-04*(TGAS/300.D0)**(0.161D0)*EXP(-9047.736D0/TGAS)*CAT_SWITCH
  rrt(487) = 3.600049D-08*(TGAS/300.D0)**(-0.126D0)*EXP(-15077.014D0/TGAS)*CAT_SWITCH
  rrt(488) = 9.390348D-04*(TGAS/300.D0)**(-0.117D0)*EXP(-12757.469D0/TGAS)*CAT_SWITCH
  rrt(489) = 4.935728D-41*EXP(-11597.697D0/TGAS)*CAT_SWITCH*PLASMA_SURFACE_SWITCH
  rrt(490) = rrt(482)
  rrt(491) = rrt(482)
  rrt(492) = rrt(482)
  rrt(493) = 1.328431D-16*CAT_SWITCH
  rrt(494) = 2.739889D-15*CAT_SWITCH
  rrt(495) = 2.557230D-15*CAT_SWITCH
  rrt(496) = 8.9876D-30*CAT_SWITCH*PLASMA_SURFACE_SWITCH
  rrt(497) = rrt(496)
  rrt(498) = 1.38D-13*CAT_SWITCH*PLASMA_SURFACE_SWITCH
  rrt(499) = 1.44D-14*CAT_SWITCH*PLASMA_SURFACE_SWITCH
  rrt(500) = 5.04D-14*CAT_SWITCH*PLASMA_SURFACE_SWITCH
  rrt(501) = 9.0066D-70*CAT_SWITCH*PLASMA_SURFACE_SWITCH
  rrt(502) = 8.4105D-68*CAT_SWITCH*PLASMA_SURFACE_SWITCH
  rrt(503) = 5.2349D-67*CAT_SWITCH*PLASMA_SURFACE_SWITCH
  rrt(504) = rrt(503)
  rrt(505) = rrt(503)
  rrt(506) = rrt(502)
  rrt(507) = rrt(502)
  rrt(508) = 8.9524D-69*CAT_SWITCH*PLASMA_SURFACE_SWITCH
  rrt(509) = rrt(503)
  rrt(510) = rrt(503)
  rrt(511) = rrt(503)
  rrt(512) = rrt(503)
  rrt(513) = 8.3780D-68*CAT_SWITCH
  rrt(514) = rrt(501)
  rrt(515) = rrt(502)
  rrt(516) = rrt(503)
  rrt(517) = rrt(503)
  rrt(518) = 3.3382D-68*CAT_SWITCH
  rrt(:) = rrt(:) * reaction_scale(:)
  where( lreaction_block(:) ) rrt(:) = 0.0d0
  return
end subroutine ZDPlasKin_reac_rates
!-----------------------------------------------------------------------------------------------------------------------------------
!
! END OF FILE
!
!-----------------------------------------------------------------------------------------------------------------------------------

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
! Sun Mar 15 00:44:06 2026
!
!-----------------------------------------------------------------------------------------------------------------------------------
!
! ELEMENTS:  N  H  E FE 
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
  integer, parameter :: species_max = 51, species_electrons = 32, species_length = 8, reactions_max = 466, reactions_length = 35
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
  double precision                          :: rrt(reactions_max), mrtm(species_max, reactions_max), ZDPlasKin_cfg(14)
  logical, private                          :: lZDPlasKin_init = .false., lprint, lstat_accum, ldensity_constant, &
                                               density_constant(species_max), lgas_heating
!
! qtplaskin config
!
  logical, private                          :: lqtplaskin, lqtplaskin_first = .true.
  double precision, parameter, private      :: qtplaskin_atol = 1.00D+00, qtplaskin_rtol = 1.00D-02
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
  integer, parameter, private               :: bolsig_species_max = 8, bolsig_species_length = 7, bolsig_rates_max = 65 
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
  / 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,-1,-1, 1, 1, 1, 1, 1, 1, 1, 1, 1,&
    1, 1, 1, 0, 0, 0, 0, 0, 0/
  data species_name(1:species_max) &
  /"NH3     ","N2      ","H2      ","NH3(V2) ","NH3(V4) ","NH3(V13)","H2(V1)  ","H2(V2)  ","H2(V3)  ","N2(V1)  ","N2(V2)  ",&
   "N2(V3)  ","N2(V4)  ","N2(V5)  ","N2(V6)  ","N2(V7)  ","N2(V8)  ","NH3(E1) ","NH3(E2) ","NH3(A)  ","H2(A)   ","N2(A3)  ",&
   "N2(B3)  ","N2(A'1) ","N2(C3)  ","N(2D)   ","N(2P)   ","N       ","H       ","NH      ","NH2     ","E       ","H^-     ",&
   "N^+     ","N2^+    ","N3^+    ","N4^+    ","H^+     ","H2^+    ","H3^+    ","NH^+    ","N2H^+   ","NH2^+   ","NH3^+   ",&
   "NH4^+   ","NH3FE   ","NH2FE   ","NHFE    ","NFE     ","HFE     ","FE      "/
  data reaction_sign(1:54) &
  /"bolsig:NH3->NH3(A)                 ","bolsig:NH3->NH3^+                  ","bolsig:NH3->NH2^++H                ",&
   "bolsig:NH3->NH^++H2                ","bolsig:NH3->N^++H2+H               ","bolsig:NH3->NH2+H^+                ",&
   "bolsig:NH3->NH+H2^+                ","bolsig:NH3->NH3^-(TOTAL)           ","bolsig:NH3->NH3(V2)(0.118EV)       ",&
   "bolsig:NH3->NH3(V4)(0.202EV)       ","bolsig:NH3->NH3(V13)(0.42EV)       ","bolsig:NH3->NH3(E1)(5.72EV)        ",&
   "bolsig:NH3->NH3(E2)(8.65EV)        ","bolsig:NH3(V2)->NH3^+              ","bolsig:NH3(V2)->NH2                ",&
   "bolsig:NH3(V2)->NH                 ","bolsig:NH2->NH2^+                  ","bolsig:NH2->NH^+                   ",&
   "E+NH2=>E+NH+H                      ","E+NH2=>E+N+H2                      ","bolsig:NH->NH^+                    ",&
   "bolsig:NH->N^+                     ","E+NH=>E+N+H                        ","bolsig:H2->H^-+H                   ",&
   "bolsig:H2->H2(J0-2)(0.044EV)       ","bolsig:H2->H2(J1-3)(0.073EV)       ","bolsig:H2->H2^+                    ",&
   "bolsig:H2->H^+                     ","bolsig:H2->H2(V1)(0.516EV)         ","bolsig:H2->H2(V2)(1EV)             ",&
   "bolsig:H2->H2(V3)(1.5EV)           ","bolsig:H2->H2(B3SIG)(8.9EV)        ","bolsig:H2->H2(B1SIG)(11.3EV)       ",&
   "bolsig:H2->H2(C3PI)(11.75EV)       ","bolsig:H2->H2(A3SIG)(11.8EV)       ","bolsig:H2->H2(C1PI)(12.4EV)        ",&
   "bolsig:H2->H2(G1SIG)(13.86EV)      ","bolsig:H2->H2(D3PI)(14.0EV)        ","bolsig:H2->H2(RYDBERG_SUM)(15.2EV) ",&
   "bolsig:H2->H(15.0EV)               ","bolsig:H2->H(16.6EV)               ","bolsig:H->H^+                      ",&
   "bolsig:N2->N2(V1)                  ","bolsig:N2->N2(V1RES)               ","bolsig:N2->N2(V2)                  ",&
   "bolsig:N2->N2(V3)                  ","bolsig:N2->N2(V4)                  ","bolsig:N2->N2(V5)                  ",&
   "bolsig:N2->N2(V6)                  ","bolsig:N2->N2(V7)                  ","bolsig:N2->N2(V8)                  ",&
   "bolsig:N2->N2(A3,V0-4)             ","bolsig:N2->N2(A3,V5-9)             ","bolsig:N2->N2(A3,V10-)             "/
  data reaction_sign(55:108) &
  /"bolsig:N2->N2(B3)                  ","bolsig:N2->N2(W3)                  ","bolsig:N2->N2(B'3)                 ",&
   "bolsig:N2->N2(A'1)                 ","bolsig:N2->N2(A1)                  ","bolsig:N2->N2(W1)                  ",&
   "bolsig:N2->N2(C3)                  ","bolsig:N2->N2(E3)                  ","bolsig:N2->N2(A''1)                ",&
   "bolsig:N2->N2(SUM)                 ","bolsig:N2->N2^+                    ","bolsig:N2->N+N(2D)                 ",&
   "bolsig:N2->N+N(2P)                 ","bolsig:N->N^+                      ","N+N+N2=>N2(A3)+N2                  ",&
   "N+N+H2=>N2(A3)+H2                  ","N+N+N=>N2(A3)+N                    ","N+N+H=>N2(A3)+H                    ",&
   "N+N+N2=>N2(B3)+N2                  ","N+N+H2=>N2(B3)+H2                  ","N+N+N=>N2(B3)+N                    ",&
   "N+N+H=>N2(B3)+H                    ","N+N+N2=>N2+N2                      ","N+N+H2=>N2+H2                      ",&
   "H+H+H2=>H2+H2                      ","H+H+N2=>H2+N2                      ","N+H+N2=>NH+N2                      ",&
   "N+H+H2=>NH+H2                      ","H+NH+N2=>NH2+N2                    ","H+NH+H2=>NH2+H2                    ",&
   "H+NH2+N2=>NH3+N2                   ","H+NH2+H2=>NH3+H2                   ","NH+H2+N2=>NH3+N2                   ",&
   "NH+H2+H2=>NH3+H2                   ","N+H2+N2=>NH2+N2                    ","N+H2+H2=>NH2+H2                    ",&
   "H^++H+ANY_NEUTRAL=>H2^++ANY_NEUTRAL","N^++N2+N=>N2^++N2                  ","H^-+H2^++N2=>H2+H+N2               ",&
   "H^-+H2^++H2=>H2+H+H2               ","H^-+H2^++N=>H2+H+N                 ","H^-+H2^++H=>H2+H+H                 ",&
   "H^-+H3^++N2=>H2+H2+N2              ","H^-+H3^++H2=>H2+H2+H2              ","H^-+H3^++N=>H2+H2+N                ",&
   "H^-+H3^++H=>H2+H2+H                ","H^-+N2^++N2=>N2+H+N2               ","H^-+N2^++H2=>N2+H+H2               ",&
   "H^-+N2^++N=>N2+H+N                 ","H^-+N2^++H=>N2+H+H                 ","H^-+N4^++N2=>N2+N2+H+N2            ",&
   "H^-+N4^++H2=>N2+N2+H+H2            ","H^-+N4^++N=>N2+N2+H+N              ","H^-+N4^++H=>N2+N2+H+H              "/
  data reaction_sign(109:162) &
  /"H^-+N2H^++N2=>N2+H2+N2             ","H^-+N2H^++H2=>N2+H2+H2             ","H^-+N2H^++N=>N2+H2+N               ",&
   "H^-+N2H^++H=>N2+H2+H               ","E+H2^+=>H+H                        ","E+H3^+=>H+H+H                      ",&
   "E+H3^+=>H2+H                       ","E+N2^+=>N+N                        ","E+N2^+=>N+N(2D)                    ",&
   "E+N2^+=>N+N(2P)                    ","E+N3^+=>N2+N                       ","E+N4^+=>N2+N2                      ",&
   "E+N4^+=>N2+N+N                     ","E+N2H^+=>N2+H                      ","E+N^+=>N                           ",&
   "E+H^+=>H                           ","E+NH^+=>N+H                        ","E+NH2^+=>NH+H                      ",&
   "E+NH2^+=>N+H+H                     ","E+NH3^+=>NH+H+H                    ","E+NH3^+=>NH2+H                     ",&
   "E+NH4^+=>NH2+H2                    ","E+NH4^+=>NH2+H+H                   ","E+NH4^+=>NH3+H                     ",&
   "E+N2H^+=>NH+N                      ","E+H^++E=>H+E                       ","E+N^++E=>N+E                       ",&
   "E+N2^++E=>N2+E                     ","E+H2^++E=>H2+E                     ","E+N3^+=>N+N2(B3)                   ",&
   "E+N3^+=>N+N2(A3)                   ","E+N^++N2=>N+N2                     ","E+N2^++N2=>N2(B3)+N2               ",&
   "NH^++E=>N+H                        ","NH2^++E=>NH+H                      ","NH2^++E=>N+2H                      ",&
   "NH3^++E=>NH+2H                     ","NH3^++E=>NH2+H                     ","NH4^++E=>NH3+H                     ",&
   "NH4^++E=>NH2+2H                    ","N2H^++E=>N2+H                      ","N+NH=>H+N2                         ",&
   "H+NH=>N+H2                         ","NH+NH=>H2+N2                       ","NH+NH=>N+NH2                       ",&
   "NH+NH=>N2+2H                       ","H+NH2=>H2+NH                       ","N+NH2=>N2+2H                       ",&
   "N+NH2=>N2+H2                       ","NH+NH2=>NH3+N                      ","H2+NH2=>NH3+H                      ",&
   "H+NH3=>NH2+H2                      ","NH2+NH2=>NH+NH3                    ","NH3+ANY_NEUTRAL=>NH2+H+ANY_NEUTRAL "/
  data reaction_sign(163:216) &
  /"NH3+ANY_NEUTRAL=>NH+H2+ANY_NEUTRAL ","N+H2=>NH+H                         ","N2+H=>NH+N                         ",&
   "H2+NH=>H+NH2                       ","NH3+NH=>NH2+NH2                    ","NH2+N=>NH+NH                       ",&
   "N2(V1)+NH3=>N2+NH3(V2)             ","N2(V2)+NH3=>N2+NH3(V2)             ","N2(V3)+NH3=>N2+NH3(V2)             ",&
   "N2(V4)+NH3=>N2+NH3(V2)             ","N2(V5)+NH3=>N2+NH3(V2)             ","N2(V6)+NH3=>N2+NH3(V2)             ",&
   "N2(V7)+NH3=>N2+NH3(V2)             ","N2(V8)+NH3=>N2+NH3(V2)             ","H2^++NH3=>NH3^++H2                 ",&
   "H2^++H=>H^++H2                     ","N2(A3)+NH3=>N2+NH2+H               ","N2(A'1)+N2=>N2(B3)+N2              ",&
   "N2(A'1)+N2=>N2(C3)+N2              ","N2(B3)+H2=>N2(A3)+H2               ","N2(B3)+N2=>N2(A3)+N2               ",&
   "N2(B3)+N=>N2(A3)+N                 ","N2(B3)+N2=>N2(A3)+N2(V6)           ","N2(B3)+N2(V1)=>N2(A3)+N2(V7)       ",&
   "N2(B3)+N2(V2)=>N2(A3)+N2(V8)       ","N2(C3)+N2=>N2(B3)+N2(A3)           ","N(2D)+N2=>N+N2                     ",&
   "N(2D)+H2=>NH+H                     ","N(2D)+NH3=>NH+NH2                  ","N(2P)+N2=>N+N2                     ",&
   "N(2P)+N=>N(2D)+N                   ","N(2P)+H2=>H+NH                     ","N(2P)=>N(2D)                       ",&
   "N(2D)=>N                           ","N(2P)=>N                           ","H^-+H2^+=>H+H+H                    ",&
   "H^-+H3^+=>H2+H+H                   ","H^-+N2^+=>N2+H                     ","H^-+N4^+=>N2+N2+H                  ",&
   "H^-+N2H^+=>N2+H2                   ","N2^++NH3=>NH3^++N2                 ","H2^++H2=>H3^++H                    ",&
   "N^++NH3=>N2H^++H2                  ","N2^++H2=>N2H^++H                   ","H2^++N2=>H+N2H^+                   ",&
   "NH^++N2=>N2H^++N                   ","N2H^++NH3=>N2+NH4^+                ","NH^++NH3=>NH4^++N                  ",&
   "NH2^++NH3=>NH+NH4^+                ","NH3^++NH3=>NH2+NH4^+               ","N2^++N2(A3)=>N+N3^+                ",&
   "N3^++N=>N2+N2^+                    ","N2^++N2+N=>N3^++N2                 ","N^++N2+N2=>N3^++N2                 "/
  data reaction_sign(217:270) &
  /"N2^++N2+N2=>N4^++N2                ","N4^++N=>N2+N2+N^+                  ","N4^++N2=>N2+N2+N2^+                ",&
   "E+N^++ANY_NEUTRAL=>N+ANY_NEUTRAL   ","E+N2^++ANY_NEUTRAL=>N2+ANY_NEUTRAL ","N2(A'1)+H2=>2H+N2                  ",&
   "N2(A'1)+H=>H+N2                    ","N2(A'1)+N=>N2+N                    ","N2(A'1)+N2=>N2+N2                  ",&
   "N2(A'1)+N2(A'1)=>E+N2^++N2         ","N2(A'1)+N2(A'1)=>E+N4^+            ","N2(A'1)+H=>NH+N                    ",&
   "N2(A'1)+N2(A3)=>N4^++E             ","N2(A3)+N=>N2+N                     ","N2(A3)+N=>N(2P)+N2                 ",&
   "N2(A3)+N2=>N2+N2                   ","N2(A3)+N2(A3)=>N2+N2(B3)           ","N2(A3)+N2(A3)=>N2+N2(C3)           ",&
   "N2(A3)+N2(A3)=>N2+N2(A3)           ","N2(A3)+H=>N2+H                     ","N2(A3)+H2=>N2+2H                   ",&
   "N2(A3)+NH3=>N2+NH3                 ","N2(A3)+N2(A'1)=>E+N2^++N2          ","N2(A3)+N2(A'1)=>E+N4^+             ",&
   "N2(A3)+N2(V6)=>N2(B3)+N2           ","N2(A3)+N2(V7)=>N2(B3)+N2(V1)       ","N2(A3)+N2(V8)=>N2(B3)+N2(V2)       ",&
   "N2(A3)+N2(A3)=>N2+N+N              ","N2(A3)+H=>NH+N                     ","N2(B3)+N2=>N2+N2                   ",&
   "N2(B3)+H=>NH+N                     ","N2(B3)+N=>N2(A'1)+N                ","N2(B3)+N2=>N2(C3)+N2               ",&
   "N2(B3)+N2(A3)=>N2(C3)+N2           ","N2(C3)+N2=>N2(A'1)+N2              ","N2(C3)+N=>N2(B3)+N                 ",&
   "N2(C3)+N2=>N2+N2                   ","N2(C3)+N2=>N2(B3)+N2               ","N2(C3)+H=>NH+N                     ",&
   "N2(V1)+N=>N2+N                     ","N2(V2)+N=>N2(V1)+N                 ","N2(V3)+N=>N2(V2)+N                 ",&
   "N2(V4)+N=>N2(V3)+N                 ","N2(V5)+N=>N2(V4)+N                 ","N2(V6)+N=>N2(V5)+N                 ",&
   "N2(V7)+N=>N2(V6)+N                 ","N2(V8)+N=>N2(V7)+N                 ","N2(V1)+N2=>N2+N2                   ",&
   "N2(V2)+N2=>N2(V1)+N2               ","N2(V3)+N2=>N2(V2)+N2               ","N2(V4)+N2=>N2(V3)+N2               ",&
   "N2(V5)+N2=>N2(V4)+N2               ","N2(V6)+N2=>N2(V5)+N2               ","N2(V7)+N2=>N2(V6)+N2               "/
  data reaction_sign(271:324) &
  /"N2(V8)+N2=>N2(V7)+N2               ","N2(V1)+H2=>N2+H2                   ","N2(V2)+H2=>N2(V1)+H2               ",&
   "N2(V3)+H2=>N2(V2)+H2               ","N2(V4)+H2=>N2(V3)+H2               ","N2(V5)+H2=>N2(V4)+H2               ",&
   "N2(V6)+H2=>N2(V5)+H2               ","N2(V7)+H2=>N2(V6)+H2               ","N2(V8)+H2=>N2(V7)+H2               ",&
   "N2(V1)+H=>N2+H                     ","N2(V2)+H=>N2(V1)+H                 ","N2(V3)+H=>N2(V2)+H                 ",&
   "N2(V4)+H=>N2(V3)+H                 ","N2(V5)+H=>N2(V4)+H                 ","N2(V6)+H=>N2(V5)+H                 ",&
   "N2(V7)+H=>N2(V6)+H                 ","N2(V8)+H=>N2(V7)+H                 ","H2(V1)+H2=>H2+H2                   ",&
   "H2(V2)+H2=>H2(V1)+H2               ","H2(V3)+H2=>H2(V2)+H2               ","H2(V1)+N2=>H2+N2                   ",&
   "H2(V2)+N2=>H2(V1)+N2               ","H2(V3)+N2=>H2(V2)+N2               ","H2(V1)+H=>H2+H                     ",&
   "H2(V2)+H=>H2(V1)+H                 ","H2(V3)+H=>H2(V2)+H                 ","N2(V1)+N2(V1)=>N2+N2(V2)           ",&
   "N2(V1)+N2(V2)=>N2+N2(V3)           ","N2(V1)+N2(V3)=>N2+N2(V4)           ","N2(V1)+N2(V4)=>N2+N2(V5)           ",&
   "N2(V1)+N2(V5)=>N2+N2(V6)           ","N2(V1)+N2(V6)=>N2+N2(V7)           ","N2(V1)+N2(V7)=>N2+N2(V8)           ",&
   "N2(V2)+N2=>N2(V1)+N2(V1)           ","N2(V2)+N2(V2)=>N2(V1)+N2(V3)       ","N2(V2)+N2(V3)=>N2(V1)+N2(V4)       ",&
   "N2(V2)+N2(V4)=>N2(V1)+N2(V5)       ","N2(V2)+N2(V5)=>N2(V1)+N2(V6)       ","N2(V2)+N2(V6)=>N2(V1)+N2(V7)       ",&
   "N2(V2)+N2(V7)=>N2(V1)+N2(V8)       ","N2(V3)+N2=>N2(V2)+N2(V1)           ","N2(V3)+N2(V1)=>N2(V2)+N2(V2)       ",&
   "N2(V3)+N2(V3)=>N2(V2)+N2(V4)       ","N2(V3)+N2(V4)=>N2(V2)+N2(V5)       ","N2(V3)+N2(V5)=>N2(V2)+N2(V6)       ",&
   "N2(V3)+N2(V6)=>N2(V2)+N2(V7)       ","N2(V3)+N2(V7)=>N2(V2)+N2(V8)       ","N2(V4)+N2=>N2(V3)+N2(V1)           ",&
   "N2(V4)+N2(V1)=>N2(V3)+N2(V2)       ","N2(V4)+N2(V2)=>N2(V3)+N2(V3)       ","N2(V4)+N2(V4)=>N2(V3)+N2(V5)       ",&
   "N2(V4)+N2(V5)=>N2(V3)+N2(V6)       ","N2(V4)+N2(V6)=>N2(V3)+N2(V7)       ","N2(V4)+N2(V7)=>N2(V3)+N2(V8)       "/
  data reaction_sign(325:378) &
  /"N2(V5)+N2=>N2(V4)+N2(V1)           ","N2(V5)+N2(V1)=>N2(V4)+N2(V2)       ","N2(V5)+N2(V2)=>N2(V4)+N2(V3)       ",&
   "N2(V5)+N2(V3)=>N2(V4)+N2(V4)       ","N2(V5)+N2(V5)=>N2(V4)+N2(V6)       ","N2(V5)+N2(V6)=>N2(V4)+N2(V7)       ",&
   "N2(V5)+N2(V7)=>N2(V4)+N2(V8)       ","N2(V6)+N2=>N2(V5)+N2(V1)           ","N2(V6)+N2(V1)=>N2(V5)+N2(V2)       ",&
   "N2(V6)+N2(V2)=>N2(V5)+N2(V3)       ","N2(V6)+N2(V3)=>N2(V5)+N2(V4)       ","N2(V6)+N2(V4)=>N2(V5)+N2(V5)       ",&
   "N2(V6)+N2(V6)=>N2(V5)+N2(V7)       ","N2(V6)+N2(V7)=>N2(V5)+N2(V8)       ","N2(V7)+N2=>N2(V6)+N2(V1)           ",&
   "N2(V7)+N2(V1)=>N2(V6)+N2(V2)       ","N2(V7)+N2(V2)=>N2(V6)+N2(V3)       ","N2(V7)+N2(V3)=>N2(V6)+N2(V4)       ",&
   "N2(V7)+N2(V4)=>N2(V6)+N2(V5)       ","N2(V7)+N2(V5)=>N2(V6)+N2(V6)       ","N2(V7)+N2(V7)=>N2(V6)+N2(V8)       ",&
   "N2(V8)+N2=>N2(V7)+N2(V1)           ","N2(V8)+N2(V1)=>N2(V7)+N2(V2)       ","N2(V8)+N2(V2)=>N2(V7)+N2(V3)       ",&
   "N2(V8)+N2(V3)=>N2(V7)+N2(V4)       ","N2(V8)+N2(V4)=>N2(V7)+N2(V5)       ","N2(V8)+N2(V5)=>N2(V7)+N2(V6)       ",&
   "N2(V8)+N2(V6)=>N2(V7)+N2(V7)       ","H2(V1)+H2(V1)=>H2+H2(V2)           ","H2(V1)+H2(V2)=>H2+H2(V3)           ",&
   "H2(V2)+H2=>H2(V1)+H2(V1)           ","H2(V2)+H2(V2)=>H2(V1)+H2(V3)       ","H2(V3)+H2=>H2(V2)+H2(V1)           ",&
   "H2(V3)+H2(V1)=>H2(V2)+H2(V2)       ","H2(V1)+N2=>H2+N2(V1)               ","H2(V1)+N2(V1)=>H2+N2(V2)           ",&
   "H2(V1)+N2(V2)=>H2+N2(V3)           ","H2(V1)+N2(V3)=>H2+N2(V4)           ","H2(V1)+N2(V4)=>H2+N2(V5)           ",&
   "H2(V1)+N2(V5)=>H2+N2(V6)           ","H2(V1)+N2(V6)=>H2+N2(V7)           ","H2(V1)+N2(V7)=>H2+N2(V8)           ",&
   "H2(V2)+N2=>H2(V1)+N2(V1)           ","H2(V2)+N2(V1)=>H2(V1)+N2(V2)       ","H2(V2)+N2(V2)=>H2(V1)+N2(V3)       ",&
   "H2(V2)+N2(V3)=>H2(V1)+N2(V4)       ","H2(V2)+N2(V4)=>H2(V1)+N2(V5)       ","H2(V2)+N2(V5)=>H2(V1)+N2(V6)       ",&
   "H2(V2)+N2(V6)=>H2(V1)+N2(V7)       ","H2(V2)+N2(V7)=>H2(V1)+N2(V8)       ","H2(V3)+N2=>H2(V2)+N2(V1)           ",&
   "H2(V3)+N2(V1)=>H2(V2)+N2(V2)       ","H2(V3)+N2(V2)=>H2(V2)+N2(V3)       ","H2(V3)+N2(V3)=>H2(V2)+N2(V4)       "/
  data reaction_sign(379:432) &
  /"H2(V3)+N2(V4)=>H2(V2)+N2(V5)       ","H2(V3)+N2(V5)=>H2(V2)+N2(V6)       ","H2(V3)+N2(V6)=>H2(V2)+N2(V7)       ",&
   "H2(V3)+N2(V7)=>H2(V2)+N2(V8)       ","H2+N2(V1)=>H2(V1)+N2               ","H2+N2(V2)=>H2(V1)+N2(V1)           ",&
   "H2+N2(V3)=>H2(V1)+N2(V2)           ","H2+N2(V4)=>H2(V1)+N2(V3)           ","H2+N2(V5)=>H2(V1)+N2(V4)           ",&
   "H2+N2(V6)=>H2(V1)+N2(V5)           ","H2+N2(V7)=>H2(V1)+N2(V6)           ","H2+N2(V8)=>H2(V1)+N2(V7)           ",&
   "H2(V1)+N2(V1)=>H2(V2)+N2           ","H2(V1)+N2(V2)=>H2(V2)+N2(V1)       ","H2(V1)+N2(V3)=>H2(V2)+N2(V2)       ",&
   "H2(V1)+N2(V4)=>H2(V2)+N2(V3)       ","H2(V1)+N2(V5)=>H2(V2)+N2(V4)       ","H2(V1)+N2(V6)=>H2(V2)+N2(V5)       ",&
   "H2(V1)+N2(V7)=>H2(V2)+N2(V6)       ","H2(V1)+N2(V8)=>H2(V2)+N2(V7)       ","H2(V2)+N2(V1)=>H2(V3)+N2           ",&
   "H2(V2)+N2(V2)=>H2(V3)+N2(V1)       ","H2(V2)+N2(V3)=>H2(V3)+N2(V2)       ","H2(V2)+N2(V4)=>H2(V3)+N2(V3)       ",&
   "H2(V2)+N2(V5)=>H2(V3)+N2(V4)       ","H2(V2)+N2(V6)=>H2(V3)+N2(V5)       ","H2(V2)+N2(V7)=>H2(V3)+N2(V6)       ",&
   "H2(V2)+N2(V8)=>H2(V3)+N2(V7)       ","H2(V1)+N2=>H2+N2(V2)               ","H2(V1)+N2(V1)=>H2+N2(V3)           ",&
   "H2(V1)+N2(V2)=>H2+N2(V4)           ","H2(V1)+N2(V3)=>H2+N2(V5)           ","H2(V1)+N2(V4)=>H2+N2(V6)           ",&
   "H2(V1)+N2(V5)=>H2+N2(V7)           ","H2(V1)+N2(V6)=>H2+N2(V8)           ","H2(V2)+N2=>H2(V1)+N2(V2)           ",&
   "H2(V2)+N2(V1)=>H2(V1)+N2(V3)       ","H2(V2)+N2(V2)=>H2(V1)+N2(V4)       ","H2(V2)+N2(V3)=>H2(V1)+N2(V5)       ",&
   "H2(V2)+N2(V4)=>H2(V1)+N2(V6)       ","H2(V2)+N2(V5)=>H2(V1)+N2(V7)       ","H2(V2)+N2(V6)=>H2(V1)+N2(V8)       ",&
   "H2(V3)+N2=>H2(V2)+N2(V2)           ","H2(V3)+N2(V1)=>H2(V2)+N2(V3)       ","H2(V3)+N2(V2)=>H2(V2)+N2(V4)       ",&
   "H2(V3)+N2(V3)=>H2(V2)+N2(V5)       ","H2(V3)+N2(V4)=>H2(V2)+N2(V6)       ","H2(V3)+N2(V5)=>H2(V2)+N2(V7)       ",&
   "H2(V3)+N2(V6)=>H2(V2)+N2(V8)       ","H2+N2(V2)=>H2(V1)+N2               ","H2+N2(V3)=>H2(V1)+N2(V1)           ",&
   "H2+N2(V4)=>H2(V1)+N2(V2)           ","H2+N2(V5)=>H2(V1)+N2(V3)           ","H2+N2(V6)=>H2(V1)+N2(V4)           "/
  data reaction_sign(433:466) &
  /"H2+N2(V7)=>H2(V1)+N2(V5)           ","H2+N2(V8)=>H2(V1)+N2(V6)           ","H2(V1)+N2(V2)=>H2(V2)+N2           ",&
   "H2(V1)+N2(V3)=>H2(V2)+N2(V1)       ","H2(V1)+N2(V4)=>H2(V2)+N2(V2)       ","H2(V1)+N2(V5)=>H2(V2)+N2(V3)       ",&
   "H2(V1)+N2(V6)=>H2(V2)+N2(V4)       ","H2(V1)+N2(V7)=>H2(V2)+N2(V5)       ","H2(V1)+N2(V8)=>H2(V2)+N2(V6)       ",&
   "H2(V2)+N2(V2)=>H2(V3)+N2           ","H2(V2)+N2(V3)=>H2(V3)+N2(V1)       ","H2(V2)+N2(V4)=>H2(V3)+N2(V2)       ",&
   "H2(V2)+N2(V5)=>H2(V3)+N2(V3)       ","H2(V2)+N2(V6)=>H2(V3)+N2(V4)       ","H2(V2)+N2(V7)=>H2(V3)+N2(V5)       ",&
   "H2(V2)+N2(V8)=>H2(V3)+N2(V6)       ","N2(B3)=>N2(A3)                     ","N2(C3)=>N2(B3)                     ",&
   "N2(A3)=>N2                         ","N2(A'1)=>N2                        ","N2(V8)=>N2(V7)                     ",&
   "N2(V7)=>N2(V6)                     ","N2(V6)=>N2(V5)                     ","N2(V5)=>N2(V4)                     ",&
   "N2(V4)=>N2(V3)                     ","N2(V3)=>N2(V2)                     ","N2(V2)=>N2(V1)                     ",&
   "N2(V1)=>N2                         ","H2(A)=>H2                          ","H2(V3)=>H2(V2)                     ",&
   "H2(V2)=>H2(V1)                     ","H2(V1)=>H2                         ","N+NFE=>N2+FE                       ",&
   "H+HFE=>H2+FE                       "/
  data bolsig_species(1:bolsig_species_max) &
  /"NH3    ","NH2    ","NH     ","N2     ","H2     ","H      ","N      ","NH3(V2)"/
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
! set config
!
!-----------------------------------------------------------------------------------------------------------------------------------
subroutine ZDPlasKin_set_config(ATOL,RTOL,SILENCE_MODE,STAT_ACCUM,QTPLASKIN_SAVE,BOLSIG_EE_FRAC,BOLSIG_IGNORE_GAS_TEMPERATURE)
  use dvode_f90_m, only : set_intermediate_opts
  implicit none
  logical, optional, intent(in) :: SILENCE_MODE, STAT_ACCUM, QTPLASKIN_SAVE, BOLSIG_IGNORE_GAS_TEMPERATURE
  double precision, optional, intent(in) :: ATOL, RTOL, BOLSIG_EE_FRAC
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
  lgas_heating        = .false.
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
111 format(i2,1x,A8)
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
311 format(401x,51(1x,i9))
312 format(A3,1x,A35,1x,51(1x,A9))
313 format(i3,1x,A35,1x,51(1x,1pd9.2))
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
  logical :: lerror
  integer, save :: iuser_data = 0
  integer :: i
  if( time < densav(0,1) ) lfirst = .true.
  if( lfirst ) then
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
      write(ifile_unit,"(466(i3))",err=200) int(mrtm(i,:))
    enddo
    lerror = .false.
200 if( lerror ) call ZDPlasKin_stop("ZDPlasKin ERROR: cannot write to file " // &
                                     "<qt_matrix.txt> (subroutine writer_save_qtplaskin)")
    close(ifile_unit)
    open(ifile_unit,file="qt_densities.txt",action="write",err=300)
    write(ifile_unit,"(1x,A14,51(111x,i2.2))",err=300) "Time_s", ( i, i = 1, species_max )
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
    write(ifile_unit,"(1x,A12,466(101x,i3.3))",err=500) "Time_s", ( i, i = 1, reactions_max )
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
      write(ifile_unit,"(1pe15.6,51(1pe13.4))") densav(0,2), densav(1:,2)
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
      call ZDPlasKin_get_rates(REACTION_RATES=rrt_loc)
      where( abs(rrt_loc(:)) < 1.0d-99 ) rrt_loc(:) = 0.0d0
      open(ifile_unit,file="qt_rates.txt",access="append")
      write(ifile_unit,"(467(1pe13.4))") densav(0,2), rrt_loc(:)
      close(ifile_unit)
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
  reac_source_local(01,001) = - reac_rate_local(001) 
  reac_source_local(20,001) = + reac_rate_local(001) 
  reac_source_local(01,002) = - reac_rate_local(002) 
  reac_source_local(32,002) = + reac_rate_local(002) 
  reac_source_local(44,002) = + reac_rate_local(002) 
  reac_source_local(01,003) = - reac_rate_local(003) 
  reac_source_local(29,003) = + reac_rate_local(003) 
  reac_source_local(32,003) = + reac_rate_local(003) 
  reac_source_local(43,003) = + reac_rate_local(003) 
  reac_source_local(01,004) = - reac_rate_local(004) 
  reac_source_local(03,004) = + reac_rate_local(004) 
  reac_source_local(32,004) = + reac_rate_local(004) 
  reac_source_local(41,004) = + reac_rate_local(004) 
  reac_source_local(01,005) = - reac_rate_local(005) 
  reac_source_local(03,005) = + reac_rate_local(005) 
  reac_source_local(29,005) = + reac_rate_local(005) 
  reac_source_local(32,005) = + reac_rate_local(005) 
  reac_source_local(34,005) = + reac_rate_local(005) 
  reac_source_local(01,006) = - reac_rate_local(006) 
  reac_source_local(31,006) = + reac_rate_local(006) 
  reac_source_local(32,006) = + reac_rate_local(006) 
  reac_source_local(38,006) = + reac_rate_local(006) 
  reac_source_local(01,007) = - reac_rate_local(007) 
  reac_source_local(30,007) = + reac_rate_local(007) 
  reac_source_local(32,007) = + reac_rate_local(007) 
  reac_source_local(39,007) = + reac_rate_local(007) 
  reac_source_local(01,008) = - reac_rate_local(008) 
  reac_source_local(31,008) = + reac_rate_local(008) 
  reac_source_local(32,008) = - reac_rate_local(008) 
  reac_source_local(33,008) = + reac_rate_local(008) 
  reac_source_local(01,009) = - reac_rate_local(009) 
  reac_source_local(04,009) = + reac_rate_local(009) 
  reac_source_local(01,010) = - reac_rate_local(010) 
  reac_source_local(05,010) = + reac_rate_local(010) 
  reac_source_local(01,011) = - reac_rate_local(011) 
  reac_source_local(06,011) = + reac_rate_local(011) 
  reac_source_local(01,012) = - reac_rate_local(012) 
  reac_source_local(29,012) = + reac_rate_local(012) 
  reac_source_local(31,012) = + reac_rate_local(012) 
  reac_source_local(01,013) = - reac_rate_local(013) 
  reac_source_local(03,013) = + reac_rate_local(013) 
  reac_source_local(30,013) = + reac_rate_local(013) 
  reac_source_local(04,014) = - reac_rate_local(014) 
  reac_source_local(32,014) = + reac_rate_local(014) 
  reac_source_local(44,014) = + reac_rate_local(014) 
  reac_source_local(04,015) = - reac_rate_local(015) 
  reac_source_local(29,015) = + reac_rate_local(015) 
  reac_source_local(31,015) = + reac_rate_local(015) 
  reac_source_local(04,016) = - reac_rate_local(016) 
  reac_source_local(29,016) = + reac_rate_local(016) * 2.d0
  reac_source_local(30,016) = + reac_rate_local(016) 
  reac_source_local(31,017) = - reac_rate_local(017) 
  reac_source_local(32,017) = + reac_rate_local(017) 
  reac_source_local(43,017) = + reac_rate_local(017) 
  reac_source_local(29,018) = + reac_rate_local(018) 
  reac_source_local(31,018) = - reac_rate_local(018) 
  reac_source_local(32,018) = + reac_rate_local(018) 
  reac_source_local(41,018) = + reac_rate_local(018) 
  reac_source_local(29,019) = + reac_rate_local(019) 
  reac_source_local(30,019) = + reac_rate_local(019) 
  reac_source_local(31,019) = - reac_rate_local(019) 
  reac_source_local(03,020) = + reac_rate_local(020) 
  reac_source_local(28,020) = + reac_rate_local(020) 
  reac_source_local(31,020) = - reac_rate_local(020) 
  reac_source_local(30,021) = - reac_rate_local(021) 
  reac_source_local(32,021) = + reac_rate_local(021) 
  reac_source_local(41,021) = + reac_rate_local(021) 
  reac_source_local(29,022) = + reac_rate_local(022) 
  reac_source_local(30,022) = - reac_rate_local(022) 
  reac_source_local(32,022) = + reac_rate_local(022) 
  reac_source_local(34,022) = + reac_rate_local(022) 
  reac_source_local(28,023) = + reac_rate_local(023) 
  reac_source_local(29,023) = + reac_rate_local(023) 
  reac_source_local(30,023) = - reac_rate_local(023) 
  reac_source_local(03,024) = - reac_rate_local(024) 
  reac_source_local(29,024) = + reac_rate_local(024) 
  reac_source_local(32,024) = - reac_rate_local(024) 
  reac_source_local(33,024) = + reac_rate_local(024) 
  reac_source_local(03,027) = - reac_rate_local(027) 
  reac_source_local(32,027) = + reac_rate_local(027) 
  reac_source_local(39,027) = + reac_rate_local(027) 
  reac_source_local(03,028) = - reac_rate_local(028) 
  reac_source_local(29,028) = + reac_rate_local(028) 
  reac_source_local(32,028) = + reac_rate_local(028) 
  reac_source_local(38,028) = + reac_rate_local(028) 
  reac_source_local(03,029) = - reac_rate_local(029) 
  reac_source_local(07,029) = + reac_rate_local(029) 
  reac_source_local(03,030) = - reac_rate_local(030) 
  reac_source_local(08,030) = + reac_rate_local(030) 
  reac_source_local(03,031) = - reac_rate_local(031) 
  reac_source_local(09,031) = + reac_rate_local(031) 
  reac_source_local(03,032) = - reac_rate_local(032) 
  reac_source_local(21,032) = + reac_rate_local(032) 
  reac_source_local(03,033) = - reac_rate_local(033) 
  reac_source_local(21,033) = + reac_rate_local(033) 
  reac_source_local(03,034) = - reac_rate_local(034) 
  reac_source_local(21,034) = + reac_rate_local(034) 
  reac_source_local(03,035) = - reac_rate_local(035) 
  reac_source_local(21,035) = + reac_rate_local(035) 
  reac_source_local(03,036) = - reac_rate_local(036) 
  reac_source_local(21,036) = + reac_rate_local(036) 
  reac_source_local(03,037) = - reac_rate_local(037) 
  reac_source_local(21,037) = + reac_rate_local(037) 
  reac_source_local(03,038) = - reac_rate_local(038) 
  reac_source_local(21,038) = + reac_rate_local(038) 
  reac_source_local(03,039) = - reac_rate_local(039) 
  reac_source_local(21,039) = + reac_rate_local(039) 
  reac_source_local(03,040) = - reac_rate_local(040) 
  reac_source_local(29,040) = + reac_rate_local(040) * 2.d0
  reac_source_local(03,041) = - reac_rate_local(041) 
  reac_source_local(29,041) = + reac_rate_local(041) * 2.d0
  reac_source_local(29,042) = - reac_rate_local(042) 
  reac_source_local(32,042) = + reac_rate_local(042) 
  reac_source_local(38,042) = + reac_rate_local(042) 
  reac_source_local(02,043) = - reac_rate_local(043) 
  reac_source_local(10,043) = + reac_rate_local(043) 
  reac_source_local(02,044) = - reac_rate_local(044) 
  reac_source_local(10,044) = + reac_rate_local(044) 
  reac_source_local(02,045) = - reac_rate_local(045) 
  reac_source_local(11,045) = + reac_rate_local(045) 
  reac_source_local(02,046) = - reac_rate_local(046) 
  reac_source_local(12,046) = + reac_rate_local(046) 
  reac_source_local(02,047) = - reac_rate_local(047) 
  reac_source_local(13,047) = + reac_rate_local(047) 
  reac_source_local(02,048) = - reac_rate_local(048) 
  reac_source_local(14,048) = + reac_rate_local(048) 
  reac_source_local(02,049) = - reac_rate_local(049) 
  reac_source_local(15,049) = + reac_rate_local(049) 
  reac_source_local(02,050) = - reac_rate_local(050) 
  reac_source_local(16,050) = + reac_rate_local(050) 
  reac_source_local(02,051) = - reac_rate_local(051) 
  reac_source_local(17,051) = + reac_rate_local(051) 
  reac_source_local(02,052) = - reac_rate_local(052) 
  reac_source_local(22,052) = + reac_rate_local(052) 
  reac_source_local(02,053) = - reac_rate_local(053) 
  reac_source_local(22,053) = + reac_rate_local(053) 
  reac_source_local(02,054) = - reac_rate_local(054) 
  reac_source_local(22,054) = + reac_rate_local(054) 
  reac_source_local(02,055) = - reac_rate_local(055) 
  reac_source_local(23,055) = + reac_rate_local(055) 
  reac_source_local(02,056) = - reac_rate_local(056) 
  reac_source_local(23,056) = + reac_rate_local(056) 
  reac_source_local(02,057) = - reac_rate_local(057) 
  reac_source_local(23,057) = + reac_rate_local(057) 
  reac_source_local(02,058) = - reac_rate_local(058) 
  reac_source_local(24,058) = + reac_rate_local(058) 
  reac_source_local(02,059) = - reac_rate_local(059) 
  reac_source_local(24,059) = + reac_rate_local(059) 
  reac_source_local(02,060) = - reac_rate_local(060) 
  reac_source_local(24,060) = + reac_rate_local(060) 
  reac_source_local(02,061) = - reac_rate_local(061) 
  reac_source_local(25,061) = + reac_rate_local(061) 
  reac_source_local(02,062) = - reac_rate_local(062) 
  reac_source_local(25,062) = + reac_rate_local(062) 
  reac_source_local(02,063) = - reac_rate_local(063) 
  reac_source_local(25,063) = + reac_rate_local(063) 
  reac_source_local(02,064) = - reac_rate_local(064) 
  reac_source_local(26,064) = + reac_rate_local(064) 
  reac_source_local(28,064) = + reac_rate_local(064) 
  reac_source_local(02,065) = - reac_rate_local(065) 
  reac_source_local(32,065) = + reac_rate_local(065) 
  reac_source_local(35,065) = + reac_rate_local(065) 
  reac_source_local(02,066) = - reac_rate_local(066) 
  reac_source_local(26,066) = + reac_rate_local(066) 
  reac_source_local(28,066) = + reac_rate_local(066) 
  reac_source_local(02,067) = - reac_rate_local(067) 
  reac_source_local(27,067) = + reac_rate_local(067) 
  reac_source_local(28,067) = + reac_rate_local(067) 
  reac_source_local(28,068) = - reac_rate_local(068) 
  reac_source_local(32,068) = + reac_rate_local(068) 
  reac_source_local(34,068) = + reac_rate_local(068) 
  reac_source_local(22,069) = + reac_rate_local(069) 
  reac_source_local(28,069) = - reac_rate_local(069) * 2.d0
  reac_source_local(22,070) = + reac_rate_local(070) 
  reac_source_local(28,070) = - reac_rate_local(070) * 2.d0
  reac_source_local(22,071) = + reac_rate_local(071) 
  reac_source_local(28,071) = - reac_rate_local(071) * 2.d0
  reac_source_local(22,072) = + reac_rate_local(072) 
  reac_source_local(28,072) = - reac_rate_local(072) * 2.d0
  reac_source_local(23,073) = + reac_rate_local(073) 
  reac_source_local(28,073) = - reac_rate_local(073) * 2.d0
  reac_source_local(23,074) = + reac_rate_local(074) 
  reac_source_local(28,074) = - reac_rate_local(074) * 2.d0
  reac_source_local(23,075) = + reac_rate_local(075) 
  reac_source_local(28,075) = - reac_rate_local(075) * 2.d0
  reac_source_local(23,076) = + reac_rate_local(076) 
  reac_source_local(28,076) = - reac_rate_local(076) * 2.d0
  reac_source_local(02,077) = + reac_rate_local(077) 
  reac_source_local(28,077) = - reac_rate_local(077) * 2.d0
  reac_source_local(02,078) = + reac_rate_local(078) 
  reac_source_local(28,078) = - reac_rate_local(078) * 2.d0
  reac_source_local(03,079) = + reac_rate_local(079) 
  reac_source_local(29,079) = - reac_rate_local(079) * 2.d0
  reac_source_local(03,080) = + reac_rate_local(080) 
  reac_source_local(29,080) = - reac_rate_local(080) * 2.d0
  reac_source_local(28,081) = - reac_rate_local(081) 
  reac_source_local(29,081) = - reac_rate_local(081) 
  reac_source_local(30,081) = + reac_rate_local(081) 
  reac_source_local(28,082) = - reac_rate_local(082) 
  reac_source_local(29,082) = - reac_rate_local(082) 
  reac_source_local(30,082) = + reac_rate_local(082) 
  reac_source_local(29,083) = - reac_rate_local(083) 
  reac_source_local(30,083) = - reac_rate_local(083) 
  reac_source_local(31,083) = + reac_rate_local(083) 
  reac_source_local(29,084) = - reac_rate_local(084) 
  reac_source_local(30,084) = - reac_rate_local(084) 
  reac_source_local(31,084) = + reac_rate_local(084) 
  reac_source_local(01,085) = + reac_rate_local(085) 
  reac_source_local(29,085) = - reac_rate_local(085) 
  reac_source_local(31,085) = - reac_rate_local(085) 
  reac_source_local(01,086) = + reac_rate_local(086) 
  reac_source_local(29,086) = - reac_rate_local(086) 
  reac_source_local(31,086) = - reac_rate_local(086) 
  reac_source_local(01,087) = + reac_rate_local(087) 
  reac_source_local(03,087) = - reac_rate_local(087) 
  reac_source_local(30,087) = - reac_rate_local(087) 
  reac_source_local(01,088) = + reac_rate_local(088) 
  reac_source_local(03,088) = - reac_rate_local(088) 
  reac_source_local(30,088) = - reac_rate_local(088) 
  reac_source_local(03,089) = - reac_rate_local(089) 
  reac_source_local(28,089) = - reac_rate_local(089) 
  reac_source_local(31,089) = + reac_rate_local(089) 
  reac_source_local(03,090) = - reac_rate_local(090) 
  reac_source_local(28,090) = - reac_rate_local(090) 
  reac_source_local(31,090) = + reac_rate_local(090) 
  reac_source_local(29,091) = - reac_rate_local(091) 
  reac_source_local(38,091) = - reac_rate_local(091) 
  reac_source_local(39,091) = + reac_rate_local(091) 
  reac_source_local(28,092) = - reac_rate_local(092) 
  reac_source_local(34,092) = - reac_rate_local(092) 
  reac_source_local(35,092) = + reac_rate_local(092) 
  reac_source_local(03,093) = + reac_rate_local(093) 
  reac_source_local(29,093) = + reac_rate_local(093) 
  reac_source_local(33,093) = - reac_rate_local(093) 
  reac_source_local(39,093) = - reac_rate_local(093) 
  reac_source_local(03,094) = + reac_rate_local(094) 
  reac_source_local(29,094) = + reac_rate_local(094) 
  reac_source_local(33,094) = - reac_rate_local(094) 
  reac_source_local(39,094) = - reac_rate_local(094) 
  reac_source_local(03,095) = + reac_rate_local(095) 
  reac_source_local(29,095) = + reac_rate_local(095) 
  reac_source_local(33,095) = - reac_rate_local(095) 
  reac_source_local(39,095) = - reac_rate_local(095) 
  reac_source_local(03,096) = + reac_rate_local(096) 
  reac_source_local(29,096) = + reac_rate_local(096) 
  reac_source_local(33,096) = - reac_rate_local(096) 
  reac_source_local(39,096) = - reac_rate_local(096) 
  reac_source_local(03,097) = + reac_rate_local(097) * 2.d0
  reac_source_local(33,097) = - reac_rate_local(097) 
  reac_source_local(40,097) = - reac_rate_local(097) 
  reac_source_local(03,098) = + reac_rate_local(098) * 2.d0
  reac_source_local(33,098) = - reac_rate_local(098) 
  reac_source_local(40,098) = - reac_rate_local(098) 
  reac_source_local(03,099) = + reac_rate_local(099) * 2.d0
  reac_source_local(33,099) = - reac_rate_local(099) 
  reac_source_local(40,099) = - reac_rate_local(099) 
  reac_source_local(03,100) = + reac_rate_local(100) * 2.d0
  reac_source_local(33,100) = - reac_rate_local(100) 
  reac_source_local(40,100) = - reac_rate_local(100) 
  reac_source_local(02,101) = + reac_rate_local(101) 
  reac_source_local(29,101) = + reac_rate_local(101) 
  reac_source_local(33,101) = - reac_rate_local(101) 
  reac_source_local(35,101) = - reac_rate_local(101) 
  reac_source_local(02,102) = + reac_rate_local(102) 
  reac_source_local(29,102) = + reac_rate_local(102) 
  reac_source_local(33,102) = - reac_rate_local(102) 
  reac_source_local(35,102) = - reac_rate_local(102) 
  reac_source_local(02,103) = + reac_rate_local(103) 
  reac_source_local(29,103) = + reac_rate_local(103) 
  reac_source_local(33,103) = - reac_rate_local(103) 
  reac_source_local(35,103) = - reac_rate_local(103) 
  reac_source_local(02,104) = + reac_rate_local(104) 
  reac_source_local(29,104) = + reac_rate_local(104) 
  reac_source_local(33,104) = - reac_rate_local(104) 
  reac_source_local(35,104) = - reac_rate_local(104) 
  reac_source_local(02,105) = + reac_rate_local(105) * 2.d0
  reac_source_local(29,105) = + reac_rate_local(105) 
  reac_source_local(33,105) = - reac_rate_local(105) 
  reac_source_local(37,105) = - reac_rate_local(105) 
  reac_source_local(02,106) = + reac_rate_local(106) * 2.d0
  reac_source_local(29,106) = + reac_rate_local(106) 
  reac_source_local(33,106) = - reac_rate_local(106) 
  reac_source_local(37,106) = - reac_rate_local(106) 
  reac_source_local(02,107) = + reac_rate_local(107) * 2.d0
  reac_source_local(29,107) = + reac_rate_local(107) 
  reac_source_local(33,107) = - reac_rate_local(107) 
  reac_source_local(37,107) = - reac_rate_local(107) 
  reac_source_local(02,108) = + reac_rate_local(108) * 2.d0
  reac_source_local(29,108) = + reac_rate_local(108) 
  reac_source_local(33,108) = - reac_rate_local(108) 
  reac_source_local(37,108) = - reac_rate_local(108) 
  reac_source_local(02,109) = + reac_rate_local(109) 
  reac_source_local(03,109) = + reac_rate_local(109) 
  reac_source_local(33,109) = - reac_rate_local(109) 
  reac_source_local(42,109) = - reac_rate_local(109) 
  reac_source_local(02,110) = + reac_rate_local(110) 
  reac_source_local(03,110) = + reac_rate_local(110) 
  reac_source_local(33,110) = - reac_rate_local(110) 
  reac_source_local(42,110) = - reac_rate_local(110) 
  reac_source_local(02,111) = + reac_rate_local(111) 
  reac_source_local(03,111) = + reac_rate_local(111) 
  reac_source_local(33,111) = - reac_rate_local(111) 
  reac_source_local(42,111) = - reac_rate_local(111) 
  reac_source_local(02,112) = + reac_rate_local(112) 
  reac_source_local(03,112) = + reac_rate_local(112) 
  reac_source_local(33,112) = - reac_rate_local(112) 
  reac_source_local(42,112) = - reac_rate_local(112) 
  reac_source_local(29,113) = + reac_rate_local(113) * 2.d0
  reac_source_local(32,113) = - reac_rate_local(113) 
  reac_source_local(39,113) = - reac_rate_local(113) 
  reac_source_local(29,114) = + reac_rate_local(114) * 3.d0
  reac_source_local(32,114) = - reac_rate_local(114) 
  reac_source_local(40,114) = - reac_rate_local(114) 
  reac_source_local(03,115) = + reac_rate_local(115) 
  reac_source_local(29,115) = + reac_rate_local(115) 
  reac_source_local(32,115) = - reac_rate_local(115) 
  reac_source_local(40,115) = - reac_rate_local(115) 
  reac_source_local(28,116) = + reac_rate_local(116) * 2.d0
  reac_source_local(32,116) = - reac_rate_local(116) 
  reac_source_local(35,116) = - reac_rate_local(116) 
  reac_source_local(26,117) = + reac_rate_local(117) 
  reac_source_local(28,117) = + reac_rate_local(117) 
  reac_source_local(32,117) = - reac_rate_local(117) 
  reac_source_local(35,117) = - reac_rate_local(117) 
  reac_source_local(27,118) = + reac_rate_local(118) 
  reac_source_local(28,118) = + reac_rate_local(118) 
  reac_source_local(32,118) = - reac_rate_local(118) 
  reac_source_local(35,118) = - reac_rate_local(118) 
  reac_source_local(02,119) = + reac_rate_local(119) 
  reac_source_local(28,119) = + reac_rate_local(119) 
  reac_source_local(32,119) = - reac_rate_local(119) 
  reac_source_local(36,119) = - reac_rate_local(119) 
  reac_source_local(02,120) = + reac_rate_local(120) * 2.d0
  reac_source_local(32,120) = - reac_rate_local(120) 
  reac_source_local(37,120) = - reac_rate_local(120) 
  reac_source_local(02,121) = + reac_rate_local(121) 
  reac_source_local(28,121) = + reac_rate_local(121) * 2.d0
  reac_source_local(32,121) = - reac_rate_local(121) 
  reac_source_local(37,121) = - reac_rate_local(121) 
  reac_source_local(02,122) = + reac_rate_local(122) 
  reac_source_local(29,122) = + reac_rate_local(122) 
  reac_source_local(32,122) = - reac_rate_local(122) 
  reac_source_local(42,122) = - reac_rate_local(122) 
  reac_source_local(28,123) = + reac_rate_local(123) 
  reac_source_local(32,123) = - reac_rate_local(123) 
  reac_source_local(34,123) = - reac_rate_local(123) 
  reac_source_local(29,124) = + reac_rate_local(124) 
  reac_source_local(32,124) = - reac_rate_local(124) 
  reac_source_local(38,124) = - reac_rate_local(124) 
  reac_source_local(28,125) = + reac_rate_local(125) 
  reac_source_local(29,125) = + reac_rate_local(125) 
  reac_source_local(32,125) = - reac_rate_local(125) 
  reac_source_local(41,125) = - reac_rate_local(125) 
  reac_source_local(29,126) = + reac_rate_local(126) 
  reac_source_local(30,126) = + reac_rate_local(126) 
  reac_source_local(32,126) = - reac_rate_local(126) 
  reac_source_local(43,126) = - reac_rate_local(126) 
  reac_source_local(28,127) = + reac_rate_local(127) 
  reac_source_local(29,127) = + reac_rate_local(127) * 2.d0
  reac_source_local(32,127) = - reac_rate_local(127) 
  reac_source_local(43,127) = - reac_rate_local(127) 
  reac_source_local(29,128) = + reac_rate_local(128) * 2.d0
  reac_source_local(30,128) = + reac_rate_local(128) 
  reac_source_local(32,128) = - reac_rate_local(128) 
  reac_source_local(44,128) = - reac_rate_local(128) 
  reac_source_local(29,129) = + reac_rate_local(129) 
  reac_source_local(31,129) = + reac_rate_local(129) 
  reac_source_local(32,129) = - reac_rate_local(129) 
  reac_source_local(44,129) = - reac_rate_local(129) 
  reac_source_local(03,130) = + reac_rate_local(130) 
  reac_source_local(31,130) = + reac_rate_local(130) 
  reac_source_local(32,130) = - reac_rate_local(130) 
  reac_source_local(45,130) = - reac_rate_local(130) 
  reac_source_local(29,131) = + reac_rate_local(131) * 2.d0
  reac_source_local(31,131) = + reac_rate_local(131) 
  reac_source_local(32,131) = - reac_rate_local(131) 
  reac_source_local(45,131) = - reac_rate_local(131) 
  reac_source_local(01,132) = + reac_rate_local(132) 
  reac_source_local(29,132) = + reac_rate_local(132) 
  reac_source_local(32,132) = - reac_rate_local(132) 
  reac_source_local(45,132) = - reac_rate_local(132) 
  reac_source_local(28,133) = + reac_rate_local(133) 
  reac_source_local(30,133) = + reac_rate_local(133) 
  reac_source_local(32,133) = - reac_rate_local(133) 
  reac_source_local(42,133) = - reac_rate_local(133) 
  reac_source_local(29,134) = + reac_rate_local(134) 
  reac_source_local(32,134) = - reac_rate_local(134) 
  reac_source_local(38,134) = - reac_rate_local(134) 
  reac_source_local(28,135) = + reac_rate_local(135) 
  reac_source_local(32,135) = - reac_rate_local(135) 
  reac_source_local(34,135) = - reac_rate_local(135) 
  reac_source_local(02,136) = + reac_rate_local(136) 
  reac_source_local(32,136) = - reac_rate_local(136) 
  reac_source_local(35,136) = - reac_rate_local(136) 
  reac_source_local(03,137) = + reac_rate_local(137) 
  reac_source_local(32,137) = - reac_rate_local(137) 
  reac_source_local(39,137) = - reac_rate_local(137) 
  reac_source_local(23,138) = + reac_rate_local(138) 
  reac_source_local(28,138) = + reac_rate_local(138) 
  reac_source_local(32,138) = - reac_rate_local(138) 
  reac_source_local(36,138) = - reac_rate_local(138) 
  reac_source_local(22,139) = + reac_rate_local(139) 
  reac_source_local(28,139) = + reac_rate_local(139) 
  reac_source_local(32,139) = - reac_rate_local(139) 
  reac_source_local(36,139) = - reac_rate_local(139) 
  reac_source_local(28,140) = + reac_rate_local(140) 
  reac_source_local(32,140) = - reac_rate_local(140) 
  reac_source_local(34,140) = - reac_rate_local(140) 
  reac_source_local(23,141) = + reac_rate_local(141) 
  reac_source_local(32,141) = - reac_rate_local(141) 
  reac_source_local(35,141) = - reac_rate_local(141) 
  reac_source_local(28,142) = + reac_rate_local(142) 
  reac_source_local(29,142) = + reac_rate_local(142) 
  reac_source_local(32,142) = - reac_rate_local(142) 
  reac_source_local(41,142) = - reac_rate_local(142) 
  reac_source_local(29,143) = + reac_rate_local(143) 
  reac_source_local(30,143) = + reac_rate_local(143) 
  reac_source_local(32,143) = - reac_rate_local(143) 
  reac_source_local(43,143) = - reac_rate_local(143) 
  reac_source_local(28,144) = + reac_rate_local(144) 
  reac_source_local(29,144) = + reac_rate_local(144) * 2.d0
  reac_source_local(32,144) = - reac_rate_local(144) 
  reac_source_local(43,144) = - reac_rate_local(144) 
  reac_source_local(29,145) = + reac_rate_local(145) * 2.d0
  reac_source_local(30,145) = + reac_rate_local(145) 
  reac_source_local(32,145) = - reac_rate_local(145) 
  reac_source_local(44,145) = - reac_rate_local(145) 
  reac_source_local(29,146) = + reac_rate_local(146) 
  reac_source_local(31,146) = + reac_rate_local(146) 
  reac_source_local(32,146) = - reac_rate_local(146) 
  reac_source_local(44,146) = - reac_rate_local(146) 
  reac_source_local(01,147) = + reac_rate_local(147) 
  reac_source_local(29,147) = + reac_rate_local(147) 
  reac_source_local(32,147) = - reac_rate_local(147) 
  reac_source_local(45,147) = - reac_rate_local(147) 
  reac_source_local(29,148) = + reac_rate_local(148) * 2.d0
  reac_source_local(31,148) = + reac_rate_local(148) 
  reac_source_local(32,148) = - reac_rate_local(148) 
  reac_source_local(45,148) = - reac_rate_local(148) 
  reac_source_local(02,149) = + reac_rate_local(149) 
  reac_source_local(29,149) = + reac_rate_local(149) 
  reac_source_local(32,149) = - reac_rate_local(149) 
  reac_source_local(42,149) = - reac_rate_local(149) 
  reac_source_local(02,150) = + reac_rate_local(150) 
  reac_source_local(28,150) = - reac_rate_local(150) 
  reac_source_local(29,150) = + reac_rate_local(150) 
  reac_source_local(30,150) = - reac_rate_local(150) 
  reac_source_local(03,151) = + reac_rate_local(151) 
  reac_source_local(28,151) = + reac_rate_local(151) 
  reac_source_local(29,151) = - reac_rate_local(151) 
  reac_source_local(30,151) = - reac_rate_local(151) 
  reac_source_local(02,152) = + reac_rate_local(152) 
  reac_source_local(03,152) = + reac_rate_local(152) 
  reac_source_local(30,152) = - reac_rate_local(152) * 2.d0
  reac_source_local(28,153) = + reac_rate_local(153) 
  reac_source_local(30,153) = - reac_rate_local(153) * 2.d0
  reac_source_local(31,153) = + reac_rate_local(153) 
  reac_source_local(02,154) = + reac_rate_local(154) 
  reac_source_local(29,154) = + reac_rate_local(154) * 2.d0
  reac_source_local(30,154) = - reac_rate_local(154) * 2.d0
  reac_source_local(03,155) = + reac_rate_local(155) 
  reac_source_local(29,155) = - reac_rate_local(155) 
  reac_source_local(30,155) = + reac_rate_local(155) 
  reac_source_local(31,155) = - reac_rate_local(155) 
  reac_source_local(02,156) = + reac_rate_local(156) 
  reac_source_local(28,156) = - reac_rate_local(156) 
  reac_source_local(29,156) = + reac_rate_local(156) * 2.d0
  reac_source_local(31,156) = - reac_rate_local(156) 
  reac_source_local(02,157) = + reac_rate_local(157) 
  reac_source_local(03,157) = + reac_rate_local(157) 
  reac_source_local(28,157) = - reac_rate_local(157) 
  reac_source_local(31,157) = - reac_rate_local(157) 
  reac_source_local(01,158) = + reac_rate_local(158) 
  reac_source_local(28,158) = + reac_rate_local(158) 
  reac_source_local(30,158) = - reac_rate_local(158) 
  reac_source_local(31,158) = - reac_rate_local(158) 
  reac_source_local(01,159) = + reac_rate_local(159) 
  reac_source_local(03,159) = - reac_rate_local(159) 
  reac_source_local(29,159) = + reac_rate_local(159) 
  reac_source_local(31,159) = - reac_rate_local(159) 
  reac_source_local(01,160) = - reac_rate_local(160) 
  reac_source_local(03,160) = + reac_rate_local(160) 
  reac_source_local(29,160) = - reac_rate_local(160) 
  reac_source_local(31,160) = + reac_rate_local(160) 
  reac_source_local(01,161) = + reac_rate_local(161) 
  reac_source_local(30,161) = + reac_rate_local(161) 
  reac_source_local(31,161) = - reac_rate_local(161) * 2.d0
  reac_source_local(01,162) = - reac_rate_local(162) 
  reac_source_local(29,162) = + reac_rate_local(162) 
  reac_source_local(31,162) = + reac_rate_local(162) 
  reac_source_local(01,163) = - reac_rate_local(163) 
  reac_source_local(03,163) = + reac_rate_local(163) 
  reac_source_local(30,163) = + reac_rate_local(163) 
  reac_source_local(03,164) = - reac_rate_local(164) 
  reac_source_local(28,164) = - reac_rate_local(164) 
  reac_source_local(29,164) = + reac_rate_local(164) 
  reac_source_local(30,164) = + reac_rate_local(164) 
  reac_source_local(02,165) = - reac_rate_local(165) 
  reac_source_local(28,165) = + reac_rate_local(165) 
  reac_source_local(29,165) = - reac_rate_local(165) 
  reac_source_local(30,165) = + reac_rate_local(165) 
  reac_source_local(03,166) = - reac_rate_local(166) 
  reac_source_local(29,166) = + reac_rate_local(166) 
  reac_source_local(30,166) = - reac_rate_local(166) 
  reac_source_local(31,166) = + reac_rate_local(166) 
  reac_source_local(01,167) = - reac_rate_local(167) 
  reac_source_local(30,167) = - reac_rate_local(167) 
  reac_source_local(31,167) = + reac_rate_local(167) * 2.d0
  reac_source_local(28,168) = - reac_rate_local(168) 
  reac_source_local(30,168) = + reac_rate_local(168) * 2.d0
  reac_source_local(31,168) = - reac_rate_local(168) 
  reac_source_local(01,169) = - reac_rate_local(169) 
  reac_source_local(02,169) = + reac_rate_local(169) 
  reac_source_local(04,169) = + reac_rate_local(169) 
  reac_source_local(10,169) = - reac_rate_local(169) 
  reac_source_local(01,170) = - reac_rate_local(170) 
  reac_source_local(02,170) = + reac_rate_local(170) 
  reac_source_local(04,170) = + reac_rate_local(170) 
  reac_source_local(11,170) = - reac_rate_local(170) 
  reac_source_local(01,171) = - reac_rate_local(171) 
  reac_source_local(02,171) = + reac_rate_local(171) 
  reac_source_local(04,171) = + reac_rate_local(171) 
  reac_source_local(12,171) = - reac_rate_local(171) 
  reac_source_local(01,172) = - reac_rate_local(172) 
  reac_source_local(02,172) = + reac_rate_local(172) 
  reac_source_local(04,172) = + reac_rate_local(172) 
  reac_source_local(13,172) = - reac_rate_local(172) 
  reac_source_local(01,173) = - reac_rate_local(173) 
  reac_source_local(02,173) = + reac_rate_local(173) 
  reac_source_local(04,173) = + reac_rate_local(173) 
  reac_source_local(14,173) = - reac_rate_local(173) 
  reac_source_local(01,174) = - reac_rate_local(174) 
  reac_source_local(02,174) = + reac_rate_local(174) 
  reac_source_local(04,174) = + reac_rate_local(174) 
  reac_source_local(15,174) = - reac_rate_local(174) 
  reac_source_local(01,175) = - reac_rate_local(175) 
  reac_source_local(02,175) = + reac_rate_local(175) 
  reac_source_local(04,175) = + reac_rate_local(175) 
  reac_source_local(16,175) = - reac_rate_local(175) 
  reac_source_local(01,176) = - reac_rate_local(176) 
  reac_source_local(02,176) = + reac_rate_local(176) 
  reac_source_local(04,176) = + reac_rate_local(176) 
  reac_source_local(17,176) = - reac_rate_local(176) 
  reac_source_local(01,177) = - reac_rate_local(177) 
  reac_source_local(03,177) = + reac_rate_local(177) 
  reac_source_local(39,177) = - reac_rate_local(177) 
  reac_source_local(44,177) = + reac_rate_local(177) 
  reac_source_local(03,178) = + reac_rate_local(178) 
  reac_source_local(29,178) = - reac_rate_local(178) 
  reac_source_local(38,178) = + reac_rate_local(178) 
  reac_source_local(39,178) = - reac_rate_local(178) 
  reac_source_local(01,179) = - reac_rate_local(179) 
  reac_source_local(02,179) = + reac_rate_local(179) 
  reac_source_local(22,179) = - reac_rate_local(179) 
  reac_source_local(29,179) = + reac_rate_local(179) 
  reac_source_local(31,179) = + reac_rate_local(179) 
  reac_source_local(23,180) = + reac_rate_local(180) 
  reac_source_local(24,180) = - reac_rate_local(180) 
  reac_source_local(24,181) = - reac_rate_local(181) 
  reac_source_local(25,181) = + reac_rate_local(181) 
  reac_source_local(22,182) = + reac_rate_local(182) 
  reac_source_local(23,182) = - reac_rate_local(182) 
  reac_source_local(22,183) = + reac_rate_local(183) 
  reac_source_local(23,183) = - reac_rate_local(183) 
  reac_source_local(22,184) = + reac_rate_local(184) 
  reac_source_local(23,184) = - reac_rate_local(184) 
  reac_source_local(02,185) = - reac_rate_local(185) 
  reac_source_local(15,185) = + reac_rate_local(185) 
  reac_source_local(22,185) = + reac_rate_local(185) 
  reac_source_local(23,185) = - reac_rate_local(185) 
  reac_source_local(10,186) = - reac_rate_local(186) 
  reac_source_local(16,186) = + reac_rate_local(186) 
  reac_source_local(22,186) = + reac_rate_local(186) 
  reac_source_local(23,186) = - reac_rate_local(186) 
  reac_source_local(11,187) = - reac_rate_local(187) 
  reac_source_local(17,187) = + reac_rate_local(187) 
  reac_source_local(22,187) = + reac_rate_local(187) 
  reac_source_local(23,187) = - reac_rate_local(187) 
  reac_source_local(02,188) = - reac_rate_local(188) 
  reac_source_local(22,188) = + reac_rate_local(188) 
  reac_source_local(23,188) = + reac_rate_local(188) 
  reac_source_local(25,188) = - reac_rate_local(188) 
  reac_source_local(26,189) = - reac_rate_local(189) 
  reac_source_local(28,189) = + reac_rate_local(189) 
  reac_source_local(03,190) = - reac_rate_local(190) 
  reac_source_local(26,190) = - reac_rate_local(190) 
  reac_source_local(29,190) = + reac_rate_local(190) 
  reac_source_local(30,190) = + reac_rate_local(190) 
  reac_source_local(01,191) = - reac_rate_local(191) 
  reac_source_local(26,191) = - reac_rate_local(191) 
  reac_source_local(30,191) = + reac_rate_local(191) 
  reac_source_local(31,191) = + reac_rate_local(191) 
  reac_source_local(27,192) = - reac_rate_local(192) 
  reac_source_local(28,192) = + reac_rate_local(192) 
  reac_source_local(26,193) = + reac_rate_local(193) 
  reac_source_local(27,193) = - reac_rate_local(193) 
  reac_source_local(03,194) = - reac_rate_local(194) 
  reac_source_local(27,194) = - reac_rate_local(194) 
  reac_source_local(29,194) = + reac_rate_local(194) 
  reac_source_local(30,194) = + reac_rate_local(194) 
  reac_source_local(26,195) = + reac_rate_local(195) 
  reac_source_local(27,195) = - reac_rate_local(195) 
  reac_source_local(26,196) = - reac_rate_local(196) 
  reac_source_local(28,196) = + reac_rate_local(196) 
  reac_source_local(27,197) = - reac_rate_local(197) 
  reac_source_local(28,197) = + reac_rate_local(197) 
  reac_source_local(29,198) = + reac_rate_local(198) * 3.d0
  reac_source_local(33,198) = - reac_rate_local(198) 
  reac_source_local(39,198) = - reac_rate_local(198) 
  reac_source_local(03,199) = + reac_rate_local(199) 
  reac_source_local(29,199) = + reac_rate_local(199) * 2.d0
  reac_source_local(33,199) = - reac_rate_local(199) 
  reac_source_local(40,199) = - reac_rate_local(199) 
  reac_source_local(02,200) = + reac_rate_local(200) 
  reac_source_local(29,200) = + reac_rate_local(200) 
  reac_source_local(33,200) = - reac_rate_local(200) 
  reac_source_local(35,200) = - reac_rate_local(200) 
  reac_source_local(02,201) = + reac_rate_local(201) * 2.d0
  reac_source_local(29,201) = + reac_rate_local(201) 
  reac_source_local(33,201) = - reac_rate_local(201) 
  reac_source_local(37,201) = - reac_rate_local(201) 
  reac_source_local(02,202) = + reac_rate_local(202) 
  reac_source_local(03,202) = + reac_rate_local(202) 
  reac_source_local(33,202) = - reac_rate_local(202) 
  reac_source_local(42,202) = - reac_rate_local(202) 
  reac_source_local(01,203) = - reac_rate_local(203) 
  reac_source_local(02,203) = + reac_rate_local(203) 
  reac_source_local(35,203) = - reac_rate_local(203) 
  reac_source_local(44,203) = + reac_rate_local(203) 
  reac_source_local(03,204) = - reac_rate_local(204) 
  reac_source_local(29,204) = + reac_rate_local(204) 
  reac_source_local(39,204) = - reac_rate_local(204) 
  reac_source_local(40,204) = + reac_rate_local(204) 
  reac_source_local(01,205) = - reac_rate_local(205) 
  reac_source_local(03,205) = + reac_rate_local(205) 
  reac_source_local(34,205) = - reac_rate_local(205) 
  reac_source_local(42,205) = + reac_rate_local(205) 
  reac_source_local(03,206) = - reac_rate_local(206) 
  reac_source_local(29,206) = + reac_rate_local(206) 
  reac_source_local(35,206) = - reac_rate_local(206) 
  reac_source_local(42,206) = + reac_rate_local(206) 
  reac_source_local(02,207) = - reac_rate_local(207) 
  reac_source_local(29,207) = + reac_rate_local(207) 
  reac_source_local(39,207) = - reac_rate_local(207) 
  reac_source_local(42,207) = + reac_rate_local(207) 
  reac_source_local(02,208) = - reac_rate_local(208) 
  reac_source_local(28,208) = + reac_rate_local(208) 
  reac_source_local(41,208) = - reac_rate_local(208) 
  reac_source_local(42,208) = + reac_rate_local(208) 
  reac_source_local(01,209) = - reac_rate_local(209) 
  reac_source_local(02,209) = + reac_rate_local(209) 
  reac_source_local(42,209) = - reac_rate_local(209) 
  reac_source_local(45,209) = + reac_rate_local(209) 
  reac_source_local(01,210) = - reac_rate_local(210) 
  reac_source_local(28,210) = + reac_rate_local(210) 
  reac_source_local(41,210) = - reac_rate_local(210) 
  reac_source_local(45,210) = + reac_rate_local(210) 
  reac_source_local(01,211) = - reac_rate_local(211) 
  reac_source_local(30,211) = + reac_rate_local(211) 
  reac_source_local(43,211) = - reac_rate_local(211) 
  reac_source_local(45,211) = + reac_rate_local(211) 
  reac_source_local(01,212) = - reac_rate_local(212) 
  reac_source_local(31,212) = + reac_rate_local(212) 
  reac_source_local(44,212) = - reac_rate_local(212) 
  reac_source_local(45,212) = + reac_rate_local(212) 
  reac_source_local(22,213) = - reac_rate_local(213) 
  reac_source_local(28,213) = + reac_rate_local(213) 
  reac_source_local(35,213) = - reac_rate_local(213) 
  reac_source_local(36,213) = + reac_rate_local(213) 
  reac_source_local(02,214) = + reac_rate_local(214) 
  reac_source_local(28,214) = - reac_rate_local(214) 
  reac_source_local(35,214) = + reac_rate_local(214) 
  reac_source_local(36,214) = - reac_rate_local(214) 
  reac_source_local(28,215) = - reac_rate_local(215) 
  reac_source_local(35,215) = - reac_rate_local(215) 
  reac_source_local(36,215) = + reac_rate_local(215) 
  reac_source_local(02,216) = - reac_rate_local(216) 
  reac_source_local(34,216) = - reac_rate_local(216) 
  reac_source_local(36,216) = + reac_rate_local(216) 
  reac_source_local(02,217) = - reac_rate_local(217) 
  reac_source_local(35,217) = - reac_rate_local(217) 
  reac_source_local(37,217) = + reac_rate_local(217) 
  reac_source_local(02,218) = + reac_rate_local(218) * 2.d0
  reac_source_local(28,218) = - reac_rate_local(218) 
  reac_source_local(34,218) = + reac_rate_local(218) 
  reac_source_local(37,218) = - reac_rate_local(218) 
  reac_source_local(02,219) = + reac_rate_local(219) 
  reac_source_local(35,219) = + reac_rate_local(219) 
  reac_source_local(37,219) = - reac_rate_local(219) 
  reac_source_local(28,220) = + reac_rate_local(220) 
  reac_source_local(32,220) = - reac_rate_local(220) 
  reac_source_local(34,220) = - reac_rate_local(220) 
  reac_source_local(02,221) = + reac_rate_local(221) 
  reac_source_local(32,221) = - reac_rate_local(221) 
  reac_source_local(35,221) = - reac_rate_local(221) 
  reac_source_local(02,222) = + reac_rate_local(222) 
  reac_source_local(03,222) = - reac_rate_local(222) 
  reac_source_local(24,222) = - reac_rate_local(222) 
  reac_source_local(29,222) = + reac_rate_local(222) * 2.d0
  reac_source_local(02,223) = + reac_rate_local(223) 
  reac_source_local(24,223) = - reac_rate_local(223) 
  reac_source_local(02,224) = + reac_rate_local(224) 
  reac_source_local(24,224) = - reac_rate_local(224) 
  reac_source_local(02,225) = + reac_rate_local(225) 
  reac_source_local(24,225) = - reac_rate_local(225) 
  reac_source_local(02,226) = + reac_rate_local(226) 
  reac_source_local(24,226) = - reac_rate_local(226) * 2.d0
  reac_source_local(32,226) = + reac_rate_local(226) 
  reac_source_local(35,226) = + reac_rate_local(226) 
  reac_source_local(24,227) = - reac_rate_local(227) * 2.d0
  reac_source_local(32,227) = + reac_rate_local(227) 
  reac_source_local(37,227) = + reac_rate_local(227) 
  reac_source_local(24,228) = - reac_rate_local(228) 
  reac_source_local(28,228) = + reac_rate_local(228) 
  reac_source_local(29,228) = - reac_rate_local(228) 
  reac_source_local(30,228) = + reac_rate_local(228) 
  reac_source_local(22,229) = - reac_rate_local(229) 
  reac_source_local(24,229) = - reac_rate_local(229) 
  reac_source_local(32,229) = + reac_rate_local(229) 
  reac_source_local(37,229) = + reac_rate_local(229) 
  reac_source_local(02,230) = + reac_rate_local(230) 
  reac_source_local(22,230) = - reac_rate_local(230) 
  reac_source_local(02,231) = + reac_rate_local(231) 
  reac_source_local(22,231) = - reac_rate_local(231) 
  reac_source_local(27,231) = + reac_rate_local(231) 
  reac_source_local(28,231) = - reac_rate_local(231) 
  reac_source_local(02,232) = + reac_rate_local(232) 
  reac_source_local(22,232) = - reac_rate_local(232) 
  reac_source_local(02,233) = + reac_rate_local(233) 
  reac_source_local(22,233) = - reac_rate_local(233) * 2.d0
  reac_source_local(23,233) = + reac_rate_local(233) 
  reac_source_local(02,234) = + reac_rate_local(234) 
  reac_source_local(22,234) = - reac_rate_local(234) * 2.d0
  reac_source_local(25,234) = + reac_rate_local(234) 
  reac_source_local(02,235) = + reac_rate_local(235) 
  reac_source_local(22,235) = - reac_rate_local(235) 
  reac_source_local(02,236) = + reac_rate_local(236) 
  reac_source_local(22,236) = - reac_rate_local(236) 
  reac_source_local(02,237) = + reac_rate_local(237) 
  reac_source_local(03,237) = - reac_rate_local(237) 
  reac_source_local(22,237) = - reac_rate_local(237) 
  reac_source_local(29,237) = + reac_rate_local(237) * 2.d0
  reac_source_local(02,238) = + reac_rate_local(238) 
  reac_source_local(22,238) = - reac_rate_local(238) 
  reac_source_local(02,239) = + reac_rate_local(239) 
  reac_source_local(22,239) = - reac_rate_local(239) 
  reac_source_local(24,239) = - reac_rate_local(239) 
  reac_source_local(32,239) = + reac_rate_local(239) 
  reac_source_local(35,239) = + reac_rate_local(239) 
  reac_source_local(22,240) = - reac_rate_local(240) 
  reac_source_local(24,240) = - reac_rate_local(240) 
  reac_source_local(32,240) = + reac_rate_local(240) 
  reac_source_local(37,240) = + reac_rate_local(240) 
  reac_source_local(02,241) = + reac_rate_local(241) 
  reac_source_local(15,241) = - reac_rate_local(241) 
  reac_source_local(22,241) = - reac_rate_local(241) 
  reac_source_local(23,241) = + reac_rate_local(241) 
  reac_source_local(10,242) = + reac_rate_local(242) 
  reac_source_local(16,242) = - reac_rate_local(242) 
  reac_source_local(22,242) = - reac_rate_local(242) 
  reac_source_local(23,242) = + reac_rate_local(242) 
  reac_source_local(11,243) = + reac_rate_local(243) 
  reac_source_local(17,243) = - reac_rate_local(243) 
  reac_source_local(22,243) = - reac_rate_local(243) 
  reac_source_local(23,243) = + reac_rate_local(243) 
  reac_source_local(02,244) = + reac_rate_local(244) 
  reac_source_local(22,244) = - reac_rate_local(244) * 2.d0
  reac_source_local(28,244) = + reac_rate_local(244) * 2.d0
  reac_source_local(22,245) = - reac_rate_local(245) 
  reac_source_local(28,245) = + reac_rate_local(245) 
  reac_source_local(29,245) = - reac_rate_local(245) 
  reac_source_local(30,245) = + reac_rate_local(245) 
  reac_source_local(02,246) = + reac_rate_local(246) 
  reac_source_local(23,246) = - reac_rate_local(246) 
  reac_source_local(23,247) = - reac_rate_local(247) 
  reac_source_local(28,247) = + reac_rate_local(247) 
  reac_source_local(29,247) = - reac_rate_local(247) 
  reac_source_local(30,247) = + reac_rate_local(247) 
  reac_source_local(23,248) = - reac_rate_local(248) 
  reac_source_local(24,248) = + reac_rate_local(248) 
  reac_source_local(23,249) = - reac_rate_local(249) 
  reac_source_local(25,249) = + reac_rate_local(249) 
  reac_source_local(02,250) = + reac_rate_local(250) 
  reac_source_local(22,250) = - reac_rate_local(250) 
  reac_source_local(23,250) = - reac_rate_local(250) 
  reac_source_local(25,250) = + reac_rate_local(250) 
  reac_source_local(24,251) = + reac_rate_local(251) 
  reac_source_local(25,251) = - reac_rate_local(251) 
  reac_source_local(23,252) = + reac_rate_local(252) 
  reac_source_local(25,252) = - reac_rate_local(252) 
  reac_source_local(02,253) = + reac_rate_local(253) 
  reac_source_local(25,253) = - reac_rate_local(253) 
  reac_source_local(23,254) = + reac_rate_local(254) 
  reac_source_local(25,254) = - reac_rate_local(254) 
  reac_source_local(25,255) = - reac_rate_local(255) 
  reac_source_local(28,255) = + reac_rate_local(255) 
  reac_source_local(29,255) = - reac_rate_local(255) 
  reac_source_local(30,255) = + reac_rate_local(255) 
  reac_source_local(02,256) = + reac_rate_local(256) 
  reac_source_local(10,256) = - reac_rate_local(256) 
  reac_source_local(10,257) = + reac_rate_local(257) 
  reac_source_local(11,257) = - reac_rate_local(257) 
  reac_source_local(11,258) = + reac_rate_local(258) 
  reac_source_local(12,258) = - reac_rate_local(258) 
  reac_source_local(12,259) = + reac_rate_local(259) 
  reac_source_local(13,259) = - reac_rate_local(259) 
  reac_source_local(13,260) = + reac_rate_local(260) 
  reac_source_local(14,260) = - reac_rate_local(260) 
  reac_source_local(14,261) = + reac_rate_local(261) 
  reac_source_local(15,261) = - reac_rate_local(261) 
  reac_source_local(15,262) = + reac_rate_local(262) 
  reac_source_local(16,262) = - reac_rate_local(262) 
  reac_source_local(16,263) = + reac_rate_local(263) 
  reac_source_local(17,263) = - reac_rate_local(263) 
  reac_source_local(02,264) = + reac_rate_local(264) 
  reac_source_local(10,264) = - reac_rate_local(264) 
  reac_source_local(10,265) = + reac_rate_local(265) 
  reac_source_local(11,265) = - reac_rate_local(265) 
  reac_source_local(11,266) = + reac_rate_local(266) 
  reac_source_local(12,266) = - reac_rate_local(266) 
  reac_source_local(12,267) = + reac_rate_local(267) 
  reac_source_local(13,267) = - reac_rate_local(267) 
  reac_source_local(13,268) = + reac_rate_local(268) 
  reac_source_local(14,268) = - reac_rate_local(268) 
  reac_source_local(14,269) = + reac_rate_local(269) 
  reac_source_local(15,269) = - reac_rate_local(269) 
  reac_source_local(15,270) = + reac_rate_local(270) 
  reac_source_local(16,270) = - reac_rate_local(270) 
  reac_source_local(16,271) = + reac_rate_local(271) 
  reac_source_local(17,271) = - reac_rate_local(271) 
  reac_source_local(02,272) = + reac_rate_local(272) 
  reac_source_local(10,272) = - reac_rate_local(272) 
  reac_source_local(10,273) = + reac_rate_local(273) 
  reac_source_local(11,273) = - reac_rate_local(273) 
  reac_source_local(11,274) = + reac_rate_local(274) 
  reac_source_local(12,274) = - reac_rate_local(274) 
  reac_source_local(12,275) = + reac_rate_local(275) 
  reac_source_local(13,275) = - reac_rate_local(275) 
  reac_source_local(13,276) = + reac_rate_local(276) 
  reac_source_local(14,276) = - reac_rate_local(276) 
  reac_source_local(14,277) = + reac_rate_local(277) 
  reac_source_local(15,277) = - reac_rate_local(277) 
  reac_source_local(15,278) = + reac_rate_local(278) 
  reac_source_local(16,278) = - reac_rate_local(278) 
  reac_source_local(16,279) = + reac_rate_local(279) 
  reac_source_local(17,279) = - reac_rate_local(279) 
  reac_source_local(02,280) = + reac_rate_local(280) 
  reac_source_local(10,280) = - reac_rate_local(280) 
  reac_source_local(10,281) = + reac_rate_local(281) 
  reac_source_local(11,281) = - reac_rate_local(281) 
  reac_source_local(11,282) = + reac_rate_local(282) 
  reac_source_local(12,282) = - reac_rate_local(282) 
  reac_source_local(12,283) = + reac_rate_local(283) 
  reac_source_local(13,283) = - reac_rate_local(283) 
  reac_source_local(13,284) = + reac_rate_local(284) 
  reac_source_local(14,284) = - reac_rate_local(284) 
  reac_source_local(14,285) = + reac_rate_local(285) 
  reac_source_local(15,285) = - reac_rate_local(285) 
  reac_source_local(15,286) = + reac_rate_local(286) 
  reac_source_local(16,286) = - reac_rate_local(286) 
  reac_source_local(16,287) = + reac_rate_local(287) 
  reac_source_local(17,287) = - reac_rate_local(287) 
  reac_source_local(03,288) = + reac_rate_local(288) 
  reac_source_local(07,288) = - reac_rate_local(288) 
  reac_source_local(07,289) = + reac_rate_local(289) 
  reac_source_local(08,289) = - reac_rate_local(289) 
  reac_source_local(08,290) = + reac_rate_local(290) 
  reac_source_local(09,290) = - reac_rate_local(290) 
  reac_source_local(03,291) = + reac_rate_local(291) 
  reac_source_local(07,291) = - reac_rate_local(291) 
  reac_source_local(07,292) = + reac_rate_local(292) 
  reac_source_local(08,292) = - reac_rate_local(292) 
  reac_source_local(08,293) = + reac_rate_local(293) 
  reac_source_local(09,293) = - reac_rate_local(293) 
  reac_source_local(03,294) = + reac_rate_local(294) 
  reac_source_local(07,294) = - reac_rate_local(294) 
  reac_source_local(07,295) = + reac_rate_local(295) 
  reac_source_local(08,295) = - reac_rate_local(295) 
  reac_source_local(08,296) = + reac_rate_local(296) 
  reac_source_local(09,296) = - reac_rate_local(296) 
  reac_source_local(02,297) = + reac_rate_local(297) 
  reac_source_local(10,297) = - reac_rate_local(297) * 2.d0
  reac_source_local(11,297) = + reac_rate_local(297) 
  reac_source_local(02,298) = + reac_rate_local(298) 
  reac_source_local(10,298) = - reac_rate_local(298) 
  reac_source_local(11,298) = - reac_rate_local(298) 
  reac_source_local(12,298) = + reac_rate_local(298) 
  reac_source_local(02,299) = + reac_rate_local(299) 
  reac_source_local(10,299) = - reac_rate_local(299) 
  reac_source_local(12,299) = - reac_rate_local(299) 
  reac_source_local(13,299) = + reac_rate_local(299) 
  reac_source_local(02,300) = + reac_rate_local(300) 
  reac_source_local(10,300) = - reac_rate_local(300) 
  reac_source_local(13,300) = - reac_rate_local(300) 
  reac_source_local(14,300) = + reac_rate_local(300) 
  reac_source_local(02,301) = + reac_rate_local(301) 
  reac_source_local(10,301) = - reac_rate_local(301) 
  reac_source_local(14,301) = - reac_rate_local(301) 
  reac_source_local(15,301) = + reac_rate_local(301) 
  reac_source_local(02,302) = + reac_rate_local(302) 
  reac_source_local(10,302) = - reac_rate_local(302) 
  reac_source_local(15,302) = - reac_rate_local(302) 
  reac_source_local(16,302) = + reac_rate_local(302) 
  reac_source_local(02,303) = + reac_rate_local(303) 
  reac_source_local(10,303) = - reac_rate_local(303) 
  reac_source_local(16,303) = - reac_rate_local(303) 
  reac_source_local(17,303) = + reac_rate_local(303) 
  reac_source_local(02,304) = - reac_rate_local(304) 
  reac_source_local(10,304) = + reac_rate_local(304) * 2.d0
  reac_source_local(11,304) = - reac_rate_local(304) 
  reac_source_local(10,305) = + reac_rate_local(305) 
  reac_source_local(11,305) = - reac_rate_local(305) * 2.d0
  reac_source_local(12,305) = + reac_rate_local(305) 
  reac_source_local(10,306) = + reac_rate_local(306) 
  reac_source_local(11,306) = - reac_rate_local(306) 
  reac_source_local(12,306) = - reac_rate_local(306) 
  reac_source_local(13,306) = + reac_rate_local(306) 
  reac_source_local(10,307) = + reac_rate_local(307) 
  reac_source_local(11,307) = - reac_rate_local(307) 
  reac_source_local(13,307) = - reac_rate_local(307) 
  reac_source_local(14,307) = + reac_rate_local(307) 
  reac_source_local(10,308) = + reac_rate_local(308) 
  reac_source_local(11,308) = - reac_rate_local(308) 
  reac_source_local(14,308) = - reac_rate_local(308) 
  reac_source_local(15,308) = + reac_rate_local(308) 
  reac_source_local(10,309) = + reac_rate_local(309) 
  reac_source_local(11,309) = - reac_rate_local(309) 
  reac_source_local(15,309) = - reac_rate_local(309) 
  reac_source_local(16,309) = + reac_rate_local(309) 
  reac_source_local(10,310) = + reac_rate_local(310) 
  reac_source_local(11,310) = - reac_rate_local(310) 
  reac_source_local(16,310) = - reac_rate_local(310) 
  reac_source_local(17,310) = + reac_rate_local(310) 
  reac_source_local(02,311) = - reac_rate_local(311) 
  reac_source_local(10,311) = + reac_rate_local(311) 
  reac_source_local(11,311) = + reac_rate_local(311) 
  reac_source_local(12,311) = - reac_rate_local(311) 
  reac_source_local(10,312) = - reac_rate_local(312) 
  reac_source_local(11,312) = + reac_rate_local(312) * 2.d0
  reac_source_local(12,312) = - reac_rate_local(312) 
  reac_source_local(11,313) = + reac_rate_local(313) 
  reac_source_local(12,313) = - reac_rate_local(313) * 2.d0
  reac_source_local(13,313) = + reac_rate_local(313) 
  reac_source_local(11,314) = + reac_rate_local(314) 
  reac_source_local(12,314) = - reac_rate_local(314) 
  reac_source_local(13,314) = - reac_rate_local(314) 
  reac_source_local(14,314) = + reac_rate_local(314) 
  reac_source_local(11,315) = + reac_rate_local(315) 
  reac_source_local(12,315) = - reac_rate_local(315) 
  reac_source_local(14,315) = - reac_rate_local(315) 
  reac_source_local(15,315) = + reac_rate_local(315) 
  reac_source_local(11,316) = + reac_rate_local(316) 
  reac_source_local(12,316) = - reac_rate_local(316) 
  reac_source_local(15,316) = - reac_rate_local(316) 
  reac_source_local(16,316) = + reac_rate_local(316) 
  reac_source_local(11,317) = + reac_rate_local(317) 
  reac_source_local(12,317) = - reac_rate_local(317) 
  reac_source_local(16,317) = - reac_rate_local(317) 
  reac_source_local(17,317) = + reac_rate_local(317) 
  reac_source_local(02,318) = - reac_rate_local(318) 
  reac_source_local(10,318) = + reac_rate_local(318) 
  reac_source_local(12,318) = + reac_rate_local(318) 
  reac_source_local(13,318) = - reac_rate_local(318) 
  reac_source_local(10,319) = - reac_rate_local(319) 
  reac_source_local(11,319) = + reac_rate_local(319) 
  reac_source_local(12,319) = + reac_rate_local(319) 
  reac_source_local(13,319) = - reac_rate_local(319) 
  reac_source_local(11,320) = - reac_rate_local(320) 
  reac_source_local(12,320) = + reac_rate_local(320) * 2.d0
  reac_source_local(13,320) = - reac_rate_local(320) 
  reac_source_local(12,321) = + reac_rate_local(321) 
  reac_source_local(13,321) = - reac_rate_local(321) * 2.d0
  reac_source_local(14,321) = + reac_rate_local(321) 
  reac_source_local(12,322) = + reac_rate_local(322) 
  reac_source_local(13,322) = - reac_rate_local(322) 
  reac_source_local(14,322) = - reac_rate_local(322) 
  reac_source_local(15,322) = + reac_rate_local(322) 
  reac_source_local(12,323) = + reac_rate_local(323) 
  reac_source_local(13,323) = - reac_rate_local(323) 
  reac_source_local(15,323) = - reac_rate_local(323) 
  reac_source_local(16,323) = + reac_rate_local(323) 
  reac_source_local(12,324) = + reac_rate_local(324) 
  reac_source_local(13,324) = - reac_rate_local(324) 
  reac_source_local(16,324) = - reac_rate_local(324) 
  reac_source_local(17,324) = + reac_rate_local(324) 
  reac_source_local(02,325) = - reac_rate_local(325) 
  reac_source_local(10,325) = + reac_rate_local(325) 
  reac_source_local(13,325) = + reac_rate_local(325) 
  reac_source_local(14,325) = - reac_rate_local(325) 
  reac_source_local(10,326) = - reac_rate_local(326) 
  reac_source_local(11,326) = + reac_rate_local(326) 
  reac_source_local(13,326) = + reac_rate_local(326) 
  reac_source_local(14,326) = - reac_rate_local(326) 
  reac_source_local(11,327) = - reac_rate_local(327) 
  reac_source_local(12,327) = + reac_rate_local(327) 
  reac_source_local(13,327) = + reac_rate_local(327) 
  reac_source_local(14,327) = - reac_rate_local(327) 
  reac_source_local(12,328) = - reac_rate_local(328) 
  reac_source_local(13,328) = + reac_rate_local(328) * 2.d0
  reac_source_local(14,328) = - reac_rate_local(328) 
  reac_source_local(13,329) = + reac_rate_local(329) 
  reac_source_local(14,329) = - reac_rate_local(329) * 2.d0
  reac_source_local(15,329) = + reac_rate_local(329) 
  reac_source_local(13,330) = + reac_rate_local(330) 
  reac_source_local(14,330) = - reac_rate_local(330) 
  reac_source_local(15,330) = - reac_rate_local(330) 
  reac_source_local(16,330) = + reac_rate_local(330) 
  reac_source_local(13,331) = + reac_rate_local(331) 
  reac_source_local(14,331) = - reac_rate_local(331) 
  reac_source_local(16,331) = - reac_rate_local(331) 
  reac_source_local(17,331) = + reac_rate_local(331) 
  reac_source_local(02,332) = - reac_rate_local(332) 
  reac_source_local(10,332) = + reac_rate_local(332) 
  reac_source_local(14,332) = + reac_rate_local(332) 
  reac_source_local(15,332) = - reac_rate_local(332) 
  reac_source_local(10,333) = - reac_rate_local(333) 
  reac_source_local(11,333) = + reac_rate_local(333) 
  reac_source_local(14,333) = + reac_rate_local(333) 
  reac_source_local(15,333) = - reac_rate_local(333) 
  reac_source_local(11,334) = - reac_rate_local(334) 
  reac_source_local(12,334) = + reac_rate_local(334) 
  reac_source_local(14,334) = + reac_rate_local(334) 
  reac_source_local(15,334) = - reac_rate_local(334) 
  reac_source_local(12,335) = - reac_rate_local(335) 
  reac_source_local(13,335) = + reac_rate_local(335) 
  reac_source_local(14,335) = + reac_rate_local(335) 
  reac_source_local(15,335) = - reac_rate_local(335) 
  reac_source_local(13,336) = - reac_rate_local(336) 
  reac_source_local(14,336) = + reac_rate_local(336) * 2.d0
  reac_source_local(15,336) = - reac_rate_local(336) 
  reac_source_local(14,337) = + reac_rate_local(337) 
  reac_source_local(15,337) = - reac_rate_local(337) * 2.d0
  reac_source_local(16,337) = + reac_rate_local(337) 
  reac_source_local(14,338) = + reac_rate_local(338) 
  reac_source_local(15,338) = - reac_rate_local(338) 
  reac_source_local(16,338) = - reac_rate_local(338) 
  reac_source_local(17,338) = + reac_rate_local(338) 
  reac_source_local(02,339) = - reac_rate_local(339) 
  reac_source_local(10,339) = + reac_rate_local(339) 
  reac_source_local(15,339) = + reac_rate_local(339) 
  reac_source_local(16,339) = - reac_rate_local(339) 
  reac_source_local(10,340) = - reac_rate_local(340) 
  reac_source_local(11,340) = + reac_rate_local(340) 
  reac_source_local(15,340) = + reac_rate_local(340) 
  reac_source_local(16,340) = - reac_rate_local(340) 
  reac_source_local(11,341) = - reac_rate_local(341) 
  reac_source_local(12,341) = + reac_rate_local(341) 
  reac_source_local(15,341) = + reac_rate_local(341) 
  reac_source_local(16,341) = - reac_rate_local(341) 
  reac_source_local(12,342) = - reac_rate_local(342) 
  reac_source_local(13,342) = + reac_rate_local(342) 
  reac_source_local(15,342) = + reac_rate_local(342) 
  reac_source_local(16,342) = - reac_rate_local(342) 
  reac_source_local(13,343) = - reac_rate_local(343) 
  reac_source_local(14,343) = + reac_rate_local(343) 
  reac_source_local(15,343) = + reac_rate_local(343) 
  reac_source_local(16,343) = - reac_rate_local(343) 
  reac_source_local(14,344) = - reac_rate_local(344) 
  reac_source_local(15,344) = + reac_rate_local(344) * 2.d0
  reac_source_local(16,344) = - reac_rate_local(344) 
  reac_source_local(15,345) = + reac_rate_local(345) 
  reac_source_local(16,345) = - reac_rate_local(345) * 2.d0
  reac_source_local(17,345) = + reac_rate_local(345) 
  reac_source_local(02,346) = - reac_rate_local(346) 
  reac_source_local(10,346) = + reac_rate_local(346) 
  reac_source_local(16,346) = + reac_rate_local(346) 
  reac_source_local(17,346) = - reac_rate_local(346) 
  reac_source_local(10,347) = - reac_rate_local(347) 
  reac_source_local(11,347) = + reac_rate_local(347) 
  reac_source_local(16,347) = + reac_rate_local(347) 
  reac_source_local(17,347) = - reac_rate_local(347) 
  reac_source_local(11,348) = - reac_rate_local(348) 
  reac_source_local(12,348) = + reac_rate_local(348) 
  reac_source_local(16,348) = + reac_rate_local(348) 
  reac_source_local(17,348) = - reac_rate_local(348) 
  reac_source_local(12,349) = - reac_rate_local(349) 
  reac_source_local(13,349) = + reac_rate_local(349) 
  reac_source_local(16,349) = + reac_rate_local(349) 
  reac_source_local(17,349) = - reac_rate_local(349) 
  reac_source_local(13,350) = - reac_rate_local(350) 
  reac_source_local(14,350) = + reac_rate_local(350) 
  reac_source_local(16,350) = + reac_rate_local(350) 
  reac_source_local(17,350) = - reac_rate_local(350) 
  reac_source_local(14,351) = - reac_rate_local(351) 
  reac_source_local(15,351) = + reac_rate_local(351) 
  reac_source_local(16,351) = + reac_rate_local(351) 
  reac_source_local(17,351) = - reac_rate_local(351) 
  reac_source_local(15,352) = - reac_rate_local(352) 
  reac_source_local(16,352) = + reac_rate_local(352) * 2.d0
  reac_source_local(17,352) = - reac_rate_local(352) 
  reac_source_local(03,353) = + reac_rate_local(353) 
  reac_source_local(07,353) = - reac_rate_local(353) * 2.d0
  reac_source_local(08,353) = + reac_rate_local(353) 
  reac_source_local(03,354) = + reac_rate_local(354) 
  reac_source_local(07,354) = - reac_rate_local(354) 
  reac_source_local(08,354) = - reac_rate_local(354) 
  reac_source_local(09,354) = + reac_rate_local(354) 
  reac_source_local(03,355) = - reac_rate_local(355) 
  reac_source_local(07,355) = + reac_rate_local(355) * 2.d0
  reac_source_local(08,355) = - reac_rate_local(355) 
  reac_source_local(07,356) = + reac_rate_local(356) 
  reac_source_local(08,356) = - reac_rate_local(356) * 2.d0
  reac_source_local(09,356) = + reac_rate_local(356) 
  reac_source_local(03,357) = - reac_rate_local(357) 
  reac_source_local(07,357) = + reac_rate_local(357) 
  reac_source_local(08,357) = + reac_rate_local(357) 
  reac_source_local(09,357) = - reac_rate_local(357) 
  reac_source_local(07,358) = - reac_rate_local(358) 
  reac_source_local(08,358) = + reac_rate_local(358) * 2.d0
  reac_source_local(09,358) = - reac_rate_local(358) 
  reac_source_local(02,359) = - reac_rate_local(359) 
  reac_source_local(03,359) = + reac_rate_local(359) 
  reac_source_local(07,359) = - reac_rate_local(359) 
  reac_source_local(10,359) = + reac_rate_local(359) 
  reac_source_local(03,360) = + reac_rate_local(360) 
  reac_source_local(07,360) = - reac_rate_local(360) 
  reac_source_local(10,360) = - reac_rate_local(360) 
  reac_source_local(11,360) = + reac_rate_local(360) 
  reac_source_local(03,361) = + reac_rate_local(361) 
  reac_source_local(07,361) = - reac_rate_local(361) 
  reac_source_local(11,361) = - reac_rate_local(361) 
  reac_source_local(12,361) = + reac_rate_local(361) 
  reac_source_local(03,362) = + reac_rate_local(362) 
  reac_source_local(07,362) = - reac_rate_local(362) 
  reac_source_local(12,362) = - reac_rate_local(362) 
  reac_source_local(13,362) = + reac_rate_local(362) 
  reac_source_local(03,363) = + reac_rate_local(363) 
  reac_source_local(07,363) = - reac_rate_local(363) 
  reac_source_local(13,363) = - reac_rate_local(363) 
  reac_source_local(14,363) = + reac_rate_local(363) 
  reac_source_local(03,364) = + reac_rate_local(364) 
  reac_source_local(07,364) = - reac_rate_local(364) 
  reac_source_local(14,364) = - reac_rate_local(364) 
  reac_source_local(15,364) = + reac_rate_local(364) 
  reac_source_local(03,365) = + reac_rate_local(365) 
  reac_source_local(07,365) = - reac_rate_local(365) 
  reac_source_local(15,365) = - reac_rate_local(365) 
  reac_source_local(16,365) = + reac_rate_local(365) 
  reac_source_local(03,366) = + reac_rate_local(366) 
  reac_source_local(07,366) = - reac_rate_local(366) 
  reac_source_local(16,366) = - reac_rate_local(366) 
  reac_source_local(17,366) = + reac_rate_local(366) 
  reac_source_local(02,367) = - reac_rate_local(367) 
  reac_source_local(07,367) = + reac_rate_local(367) 
  reac_source_local(08,367) = - reac_rate_local(367) 
  reac_source_local(10,367) = + reac_rate_local(367) 
  reac_source_local(07,368) = + reac_rate_local(368) 
  reac_source_local(08,368) = - reac_rate_local(368) 
  reac_source_local(10,368) = - reac_rate_local(368) 
  reac_source_local(11,368) = + reac_rate_local(368) 
  reac_source_local(07,369) = + reac_rate_local(369) 
  reac_source_local(08,369) = - reac_rate_local(369) 
  reac_source_local(11,369) = - reac_rate_local(369) 
  reac_source_local(12,369) = + reac_rate_local(369) 
  reac_source_local(07,370) = + reac_rate_local(370) 
  reac_source_local(08,370) = - reac_rate_local(370) 
  reac_source_local(12,370) = - reac_rate_local(370) 
  reac_source_local(13,370) = + reac_rate_local(370) 
  reac_source_local(07,371) = + reac_rate_local(371) 
  reac_source_local(08,371) = - reac_rate_local(371) 
  reac_source_local(13,371) = - reac_rate_local(371) 
  reac_source_local(14,371) = + reac_rate_local(371) 
  reac_source_local(07,372) = + reac_rate_local(372) 
  reac_source_local(08,372) = - reac_rate_local(372) 
  reac_source_local(14,372) = - reac_rate_local(372) 
  reac_source_local(15,372) = + reac_rate_local(372) 
  reac_source_local(07,373) = + reac_rate_local(373) 
  reac_source_local(08,373) = - reac_rate_local(373) 
  reac_source_local(15,373) = - reac_rate_local(373) 
  reac_source_local(16,373) = + reac_rate_local(373) 
  reac_source_local(07,374) = + reac_rate_local(374) 
  reac_source_local(08,374) = - reac_rate_local(374) 
  reac_source_local(16,374) = - reac_rate_local(374) 
  reac_source_local(17,374) = + reac_rate_local(374) 
  reac_source_local(02,375) = - reac_rate_local(375) 
  reac_source_local(08,375) = + reac_rate_local(375) 
  reac_source_local(09,375) = - reac_rate_local(375) 
  reac_source_local(10,375) = + reac_rate_local(375) 
  reac_source_local(08,376) = + reac_rate_local(376) 
  reac_source_local(09,376) = - reac_rate_local(376) 
  reac_source_local(10,376) = - reac_rate_local(376) 
  reac_source_local(11,376) = + reac_rate_local(376) 
  reac_source_local(08,377) = + reac_rate_local(377) 
  reac_source_local(09,377) = - reac_rate_local(377) 
  reac_source_local(11,377) = - reac_rate_local(377) 
  reac_source_local(12,377) = + reac_rate_local(377) 
  reac_source_local(08,378) = + reac_rate_local(378) 
  reac_source_local(09,378) = - reac_rate_local(378) 
  reac_source_local(12,378) = - reac_rate_local(378) 
  reac_source_local(13,378) = + reac_rate_local(378) 
  reac_source_local(08,379) = + reac_rate_local(379) 
  reac_source_local(09,379) = - reac_rate_local(379) 
  reac_source_local(13,379) = - reac_rate_local(379) 
  reac_source_local(14,379) = + reac_rate_local(379) 
  reac_source_local(08,380) = + reac_rate_local(380) 
  reac_source_local(09,380) = - reac_rate_local(380) 
  reac_source_local(14,380) = - reac_rate_local(380) 
  reac_source_local(15,380) = + reac_rate_local(380) 
  reac_source_local(08,381) = + reac_rate_local(381) 
  reac_source_local(09,381) = - reac_rate_local(381) 
  reac_source_local(15,381) = - reac_rate_local(381) 
  reac_source_local(16,381) = + reac_rate_local(381) 
  reac_source_local(08,382) = + reac_rate_local(382) 
  reac_source_local(09,382) = - reac_rate_local(382) 
  reac_source_local(16,382) = - reac_rate_local(382) 
  reac_source_local(17,382) = + reac_rate_local(382) 
  reac_source_local(02,383) = + reac_rate_local(383) 
  reac_source_local(03,383) = - reac_rate_local(383) 
  reac_source_local(07,383) = + reac_rate_local(383) 
  reac_source_local(10,383) = - reac_rate_local(383) 
  reac_source_local(03,384) = - reac_rate_local(384) 
  reac_source_local(07,384) = + reac_rate_local(384) 
  reac_source_local(10,384) = + reac_rate_local(384) 
  reac_source_local(11,384) = - reac_rate_local(384) 
  reac_source_local(03,385) = - reac_rate_local(385) 
  reac_source_local(07,385) = + reac_rate_local(385) 
  reac_source_local(11,385) = + reac_rate_local(385) 
  reac_source_local(12,385) = - reac_rate_local(385) 
  reac_source_local(03,386) = - reac_rate_local(386) 
  reac_source_local(07,386) = + reac_rate_local(386) 
  reac_source_local(12,386) = + reac_rate_local(386) 
  reac_source_local(13,386) = - reac_rate_local(386) 
  reac_source_local(03,387) = - reac_rate_local(387) 
  reac_source_local(07,387) = + reac_rate_local(387) 
  reac_source_local(13,387) = + reac_rate_local(387) 
  reac_source_local(14,387) = - reac_rate_local(387) 
  reac_source_local(03,388) = - reac_rate_local(388) 
  reac_source_local(07,388) = + reac_rate_local(388) 
  reac_source_local(14,388) = + reac_rate_local(388) 
  reac_source_local(15,388) = - reac_rate_local(388) 
  reac_source_local(03,389) = - reac_rate_local(389) 
  reac_source_local(07,389) = + reac_rate_local(389) 
  reac_source_local(15,389) = + reac_rate_local(389) 
  reac_source_local(16,389) = - reac_rate_local(389) 
  reac_source_local(03,390) = - reac_rate_local(390) 
  reac_source_local(07,390) = + reac_rate_local(390) 
  reac_source_local(16,390) = + reac_rate_local(390) 
  reac_source_local(17,390) = - reac_rate_local(390) 
  reac_source_local(02,391) = + reac_rate_local(391) 
  reac_source_local(07,391) = - reac_rate_local(391) 
  reac_source_local(08,391) = + reac_rate_local(391) 
  reac_source_local(10,391) = - reac_rate_local(391) 
  reac_source_local(07,392) = - reac_rate_local(392) 
  reac_source_local(08,392) = + reac_rate_local(392) 
  reac_source_local(10,392) = + reac_rate_local(392) 
  reac_source_local(11,392) = - reac_rate_local(392) 
  reac_source_local(07,393) = - reac_rate_local(393) 
  reac_source_local(08,393) = + reac_rate_local(393) 
  reac_source_local(11,393) = + reac_rate_local(393) 
  reac_source_local(12,393) = - reac_rate_local(393) 
  reac_source_local(07,394) = - reac_rate_local(394) 
  reac_source_local(08,394) = + reac_rate_local(394) 
  reac_source_local(12,394) = + reac_rate_local(394) 
  reac_source_local(13,394) = - reac_rate_local(394) 
  reac_source_local(07,395) = - reac_rate_local(395) 
  reac_source_local(08,395) = + reac_rate_local(395) 
  reac_source_local(13,395) = + reac_rate_local(395) 
  reac_source_local(14,395) = - reac_rate_local(395) 
  reac_source_local(07,396) = - reac_rate_local(396) 
  reac_source_local(08,396) = + reac_rate_local(396) 
  reac_source_local(14,396) = + reac_rate_local(396) 
  reac_source_local(15,396) = - reac_rate_local(396) 
  reac_source_local(07,397) = - reac_rate_local(397) 
  reac_source_local(08,397) = + reac_rate_local(397) 
  reac_source_local(15,397) = + reac_rate_local(397) 
  reac_source_local(16,397) = - reac_rate_local(397) 
  reac_source_local(07,398) = - reac_rate_local(398) 
  reac_source_local(08,398) = + reac_rate_local(398) 
  reac_source_local(16,398) = + reac_rate_local(398) 
  reac_source_local(17,398) = - reac_rate_local(398) 
  reac_source_local(02,399) = + reac_rate_local(399) 
  reac_source_local(08,399) = - reac_rate_local(399) 
  reac_source_local(09,399) = + reac_rate_local(399) 
  reac_source_local(10,399) = - reac_rate_local(399) 
  reac_source_local(08,400) = - reac_rate_local(400) 
  reac_source_local(09,400) = + reac_rate_local(400) 
  reac_source_local(10,400) = + reac_rate_local(400) 
  reac_source_local(11,400) = - reac_rate_local(400) 
  reac_source_local(08,401) = - reac_rate_local(401) 
  reac_source_local(09,401) = + reac_rate_local(401) 
  reac_source_local(11,401) = + reac_rate_local(401) 
  reac_source_local(12,401) = - reac_rate_local(401) 
  reac_source_local(08,402) = - reac_rate_local(402) 
  reac_source_local(09,402) = + reac_rate_local(402) 
  reac_source_local(12,402) = + reac_rate_local(402) 
  reac_source_local(13,402) = - reac_rate_local(402) 
  reac_source_local(08,403) = - reac_rate_local(403) 
  reac_source_local(09,403) = + reac_rate_local(403) 
  reac_source_local(13,403) = + reac_rate_local(403) 
  reac_source_local(14,403) = - reac_rate_local(403) 
  reac_source_local(08,404) = - reac_rate_local(404) 
  reac_source_local(09,404) = + reac_rate_local(404) 
  reac_source_local(14,404) = + reac_rate_local(404) 
  reac_source_local(15,404) = - reac_rate_local(404) 
  reac_source_local(08,405) = - reac_rate_local(405) 
  reac_source_local(09,405) = + reac_rate_local(405) 
  reac_source_local(15,405) = + reac_rate_local(405) 
  reac_source_local(16,405) = - reac_rate_local(405) 
  reac_source_local(08,406) = - reac_rate_local(406) 
  reac_source_local(09,406) = + reac_rate_local(406) 
  reac_source_local(16,406) = + reac_rate_local(406) 
  reac_source_local(17,406) = - reac_rate_local(406) 
  reac_source_local(02,407) = - reac_rate_local(407) 
  reac_source_local(03,407) = + reac_rate_local(407) 
  reac_source_local(07,407) = - reac_rate_local(407) 
  reac_source_local(11,407) = + reac_rate_local(407) 
  reac_source_local(03,408) = + reac_rate_local(408) 
  reac_source_local(07,408) = - reac_rate_local(408) 
  reac_source_local(10,408) = - reac_rate_local(408) 
  reac_source_local(12,408) = + reac_rate_local(408) 
  reac_source_local(03,409) = + reac_rate_local(409) 
  reac_source_local(07,409) = - reac_rate_local(409) 
  reac_source_local(11,409) = - reac_rate_local(409) 
  reac_source_local(13,409) = + reac_rate_local(409) 
  reac_source_local(03,410) = + reac_rate_local(410) 
  reac_source_local(07,410) = - reac_rate_local(410) 
  reac_source_local(12,410) = - reac_rate_local(410) 
  reac_source_local(14,410) = + reac_rate_local(410) 
  reac_source_local(03,411) = + reac_rate_local(411) 
  reac_source_local(07,411) = - reac_rate_local(411) 
  reac_source_local(13,411) = - reac_rate_local(411) 
  reac_source_local(15,411) = + reac_rate_local(411) 
  reac_source_local(03,412) = + reac_rate_local(412) 
  reac_source_local(07,412) = - reac_rate_local(412) 
  reac_source_local(14,412) = - reac_rate_local(412) 
  reac_source_local(16,412) = + reac_rate_local(412) 
  reac_source_local(03,413) = + reac_rate_local(413) 
  reac_source_local(07,413) = - reac_rate_local(413) 
  reac_source_local(15,413) = - reac_rate_local(413) 
  reac_source_local(17,413) = + reac_rate_local(413) 
  reac_source_local(02,414) = - reac_rate_local(414) 
  reac_source_local(07,414) = + reac_rate_local(414) 
  reac_source_local(08,414) = - reac_rate_local(414) 
  reac_source_local(11,414) = + reac_rate_local(414) 
  reac_source_local(07,415) = + reac_rate_local(415) 
  reac_source_local(08,415) = - reac_rate_local(415) 
  reac_source_local(10,415) = - reac_rate_local(415) 
  reac_source_local(12,415) = + reac_rate_local(415) 
  reac_source_local(07,416) = + reac_rate_local(416) 
  reac_source_local(08,416) = - reac_rate_local(416) 
  reac_source_local(11,416) = - reac_rate_local(416) 
  reac_source_local(13,416) = + reac_rate_local(416) 
  reac_source_local(07,417) = + reac_rate_local(417) 
  reac_source_local(08,417) = - reac_rate_local(417) 
  reac_source_local(12,417) = - reac_rate_local(417) 
  reac_source_local(14,417) = + reac_rate_local(417) 
  reac_source_local(07,418) = + reac_rate_local(418) 
  reac_source_local(08,418) = - reac_rate_local(418) 
  reac_source_local(13,418) = - reac_rate_local(418) 
  reac_source_local(15,418) = + reac_rate_local(418) 
  reac_source_local(07,419) = + reac_rate_local(419) 
  reac_source_local(08,419) = - reac_rate_local(419) 
  reac_source_local(14,419) = - reac_rate_local(419) 
  reac_source_local(16,419) = + reac_rate_local(419) 
  reac_source_local(07,420) = + reac_rate_local(420) 
  reac_source_local(08,420) = - reac_rate_local(420) 
  reac_source_local(15,420) = - reac_rate_local(420) 
  reac_source_local(17,420) = + reac_rate_local(420) 
  reac_source_local(02,421) = - reac_rate_local(421) 
  reac_source_local(08,421) = + reac_rate_local(421) 
  reac_source_local(09,421) = - reac_rate_local(421) 
  reac_source_local(11,421) = + reac_rate_local(421) 
  reac_source_local(08,422) = + reac_rate_local(422) 
  reac_source_local(09,422) = - reac_rate_local(422) 
  reac_source_local(10,422) = - reac_rate_local(422) 
  reac_source_local(12,422) = + reac_rate_local(422) 
  reac_source_local(08,423) = + reac_rate_local(423) 
  reac_source_local(09,423) = - reac_rate_local(423) 
  reac_source_local(11,423) = - reac_rate_local(423) 
  reac_source_local(13,423) = + reac_rate_local(423) 
  reac_source_local(08,424) = + reac_rate_local(424) 
  reac_source_local(09,424) = - reac_rate_local(424) 
  reac_source_local(12,424) = - reac_rate_local(424) 
  reac_source_local(14,424) = + reac_rate_local(424) 
  reac_source_local(08,425) = + reac_rate_local(425) 
  reac_source_local(09,425) = - reac_rate_local(425) 
  reac_source_local(13,425) = - reac_rate_local(425) 
  reac_source_local(15,425) = + reac_rate_local(425) 
  reac_source_local(08,426) = + reac_rate_local(426) 
  reac_source_local(09,426) = - reac_rate_local(426) 
  reac_source_local(14,426) = - reac_rate_local(426) 
  reac_source_local(16,426) = + reac_rate_local(426) 
  reac_source_local(08,427) = + reac_rate_local(427) 
  reac_source_local(09,427) = - reac_rate_local(427) 
  reac_source_local(15,427) = - reac_rate_local(427) 
  reac_source_local(17,427) = + reac_rate_local(427) 
  reac_source_local(02,428) = + reac_rate_local(428) 
  reac_source_local(03,428) = - reac_rate_local(428) 
  reac_source_local(07,428) = + reac_rate_local(428) 
  reac_source_local(11,428) = - reac_rate_local(428) 
  reac_source_local(03,429) = - reac_rate_local(429) 
  reac_source_local(07,429) = + reac_rate_local(429) 
  reac_source_local(10,429) = + reac_rate_local(429) 
  reac_source_local(12,429) = - reac_rate_local(429) 
  reac_source_local(03,430) = - reac_rate_local(430) 
  reac_source_local(07,430) = + reac_rate_local(430) 
  reac_source_local(11,430) = + reac_rate_local(430) 
  reac_source_local(13,430) = - reac_rate_local(430) 
  reac_source_local(03,431) = - reac_rate_local(431) 
  reac_source_local(07,431) = + reac_rate_local(431) 
  reac_source_local(12,431) = + reac_rate_local(431) 
  reac_source_local(14,431) = - reac_rate_local(431) 
  reac_source_local(03,432) = - reac_rate_local(432) 
  reac_source_local(07,432) = + reac_rate_local(432) 
  reac_source_local(13,432) = + reac_rate_local(432) 
  reac_source_local(15,432) = - reac_rate_local(432) 
  reac_source_local(03,433) = - reac_rate_local(433) 
  reac_source_local(07,433) = + reac_rate_local(433) 
  reac_source_local(14,433) = + reac_rate_local(433) 
  reac_source_local(16,433) = - reac_rate_local(433) 
  reac_source_local(03,434) = - reac_rate_local(434) 
  reac_source_local(07,434) = + reac_rate_local(434) 
  reac_source_local(15,434) = + reac_rate_local(434) 
  reac_source_local(17,434) = - reac_rate_local(434) 
  reac_source_local(02,435) = + reac_rate_local(435) 
  reac_source_local(07,435) = - reac_rate_local(435) 
  reac_source_local(08,435) = + reac_rate_local(435) 
  reac_source_local(11,435) = - reac_rate_local(435) 
  reac_source_local(07,436) = - reac_rate_local(436) 
  reac_source_local(08,436) = + reac_rate_local(436) 
  reac_source_local(10,436) = + reac_rate_local(436) 
  reac_source_local(12,436) = - reac_rate_local(436) 
  reac_source_local(07,437) = - reac_rate_local(437) 
  reac_source_local(08,437) = + reac_rate_local(437) 
  reac_source_local(11,437) = + reac_rate_local(437) 
  reac_source_local(13,437) = - reac_rate_local(437) 
  reac_source_local(07,438) = - reac_rate_local(438) 
  reac_source_local(08,438) = + reac_rate_local(438) 
  reac_source_local(12,438) = + reac_rate_local(438) 
  reac_source_local(14,438) = - reac_rate_local(438) 
  reac_source_local(07,439) = - reac_rate_local(439) 
  reac_source_local(08,439) = + reac_rate_local(439) 
  reac_source_local(13,439) = + reac_rate_local(439) 
  reac_source_local(15,439) = - reac_rate_local(439) 
  reac_source_local(07,440) = - reac_rate_local(440) 
  reac_source_local(08,440) = + reac_rate_local(440) 
  reac_source_local(14,440) = + reac_rate_local(440) 
  reac_source_local(16,440) = - reac_rate_local(440) 
  reac_source_local(07,441) = - reac_rate_local(441) 
  reac_source_local(08,441) = + reac_rate_local(441) 
  reac_source_local(15,441) = + reac_rate_local(441) 
  reac_source_local(17,441) = - reac_rate_local(441) 
  reac_source_local(02,442) = + reac_rate_local(442) 
  reac_source_local(08,442) = - reac_rate_local(442) 
  reac_source_local(09,442) = + reac_rate_local(442) 
  reac_source_local(11,442) = - reac_rate_local(442) 
  reac_source_local(08,443) = - reac_rate_local(443) 
  reac_source_local(09,443) = + reac_rate_local(443) 
  reac_source_local(10,443) = + reac_rate_local(443) 
  reac_source_local(12,443) = - reac_rate_local(443) 
  reac_source_local(08,444) = - reac_rate_local(444) 
  reac_source_local(09,444) = + reac_rate_local(444) 
  reac_source_local(11,444) = + reac_rate_local(444) 
  reac_source_local(13,444) = - reac_rate_local(444) 
  reac_source_local(08,445) = - reac_rate_local(445) 
  reac_source_local(09,445) = + reac_rate_local(445) 
  reac_source_local(12,445) = + reac_rate_local(445) 
  reac_source_local(14,445) = - reac_rate_local(445) 
  reac_source_local(08,446) = - reac_rate_local(446) 
  reac_source_local(09,446) = + reac_rate_local(446) 
  reac_source_local(13,446) = + reac_rate_local(446) 
  reac_source_local(15,446) = - reac_rate_local(446) 
  reac_source_local(08,447) = - reac_rate_local(447) 
  reac_source_local(09,447) = + reac_rate_local(447) 
  reac_source_local(14,447) = + reac_rate_local(447) 
  reac_source_local(16,447) = - reac_rate_local(447) 
  reac_source_local(08,448) = - reac_rate_local(448) 
  reac_source_local(09,448) = + reac_rate_local(448) 
  reac_source_local(15,448) = + reac_rate_local(448) 
  reac_source_local(17,448) = - reac_rate_local(448) 
  reac_source_local(22,449) = + reac_rate_local(449) 
  reac_source_local(23,449) = - reac_rate_local(449) 
  reac_source_local(23,450) = + reac_rate_local(450) 
  reac_source_local(25,450) = - reac_rate_local(450) 
  reac_source_local(02,451) = + reac_rate_local(451) 
  reac_source_local(22,451) = - reac_rate_local(451) 
  reac_source_local(02,452) = + reac_rate_local(452) 
  reac_source_local(24,452) = - reac_rate_local(452) 
  reac_source_local(16,453) = + reac_rate_local(453) 
  reac_source_local(17,453) = - reac_rate_local(453) 
  reac_source_local(15,454) = + reac_rate_local(454) 
  reac_source_local(16,454) = - reac_rate_local(454) 
  reac_source_local(14,455) = + reac_rate_local(455) 
  reac_source_local(15,455) = - reac_rate_local(455) 
  reac_source_local(13,456) = + reac_rate_local(456) 
  reac_source_local(14,456) = - reac_rate_local(456) 
  reac_source_local(12,457) = + reac_rate_local(457) 
  reac_source_local(13,457) = - reac_rate_local(457) 
  reac_source_local(11,458) = + reac_rate_local(458) 
  reac_source_local(12,458) = - reac_rate_local(458) 
  reac_source_local(10,459) = + reac_rate_local(459) 
  reac_source_local(11,459) = - reac_rate_local(459) 
  reac_source_local(02,460) = + reac_rate_local(460) 
  reac_source_local(10,460) = - reac_rate_local(460) 
  reac_source_local(03,461) = + reac_rate_local(461) 
  reac_source_local(21,461) = - reac_rate_local(461) 
  reac_source_local(08,462) = + reac_rate_local(462) 
  reac_source_local(09,462) = - reac_rate_local(462) 
  reac_source_local(07,463) = + reac_rate_local(463) 
  reac_source_local(08,463) = - reac_rate_local(463) 
  reac_source_local(03,464) = + reac_rate_local(464) 
  reac_source_local(07,464) = - reac_rate_local(464) 
  reac_source_local(02,465) = + reac_rate_local(465) 
  reac_source_local(28,465) = - reac_rate_local(465) 
  reac_source_local(49,465) = - reac_rate_local(465) 
  reac_source_local(51,465) = + reac_rate_local(465) 
  reac_source_local(03,466) = + reac_rate_local(466) 
  reac_source_local(29,466) = - reac_rate_local(466) 
  reac_source_local(50,466) = - reac_rate_local(466) 
  reac_source_local(51,466) = + reac_rate_local(466) 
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
  if( lgas_heating ) ZDPlasKin_cfg(1) = y(52)
  density(:) = y(1:species_max)
  call ZDPlasKin_reac_rates(t)
  rrt(001) = rrt(001) * density(01) * density(32) 
  rrt(002) = rrt(002) * density(01) * density(32) 
  rrt(003) = rrt(003) * density(01) * density(32) 
  rrt(004) = rrt(004) * density(01) * density(32) 
  rrt(005) = rrt(005) * density(01) * density(32) 
  rrt(006) = rrt(006) * density(01) * density(32) 
  rrt(007) = rrt(007) * density(01) * density(32) 
  rrt(008) = rrt(008) * density(01) * density(32) 
  rrt(009) = rrt(009) * density(01) * density(32) 
  rrt(010) = rrt(010) * density(01) * density(32) 
  rrt(011) = rrt(011) * density(01) * density(32) 
  rrt(012) = rrt(012) * density(01) * density(32) 
  rrt(013) = rrt(013) * density(01) * density(32) 
  rrt(014) = rrt(014) * density(04) * density(32) 
  rrt(015) = rrt(015) * density(04) * density(32) 
  rrt(016) = rrt(016) * density(04) * density(32) 
  rrt(017) = rrt(017) * density(31) * density(32) 
  rrt(018) = rrt(018) * density(31) * density(32) 
  rrt(019) = rrt(019) * density(31) * density(32) 
  rrt(020) = rrt(020) * density(31) * density(32) 
  rrt(021) = rrt(021) * density(30) * density(32) 
  rrt(022) = rrt(022) * density(30) * density(32) 
  rrt(023) = rrt(023) * density(30) * density(32) 
  rrt(024) = rrt(024) * density(03) * density(32) 
  rrt(025) = rrt(025) * density(03) * density(32) 
  rrt(026) = rrt(026) * density(03) * density(32) 
  rrt(027) = rrt(027) * density(03) * density(32) 
  rrt(028) = rrt(028) * density(03) * density(32) 
  rrt(029) = rrt(029) * density(03) * density(32) 
  rrt(030) = rrt(030) * density(03) * density(32) 
  rrt(031) = rrt(031) * density(03) * density(32) 
  rrt(032) = rrt(032) * density(03) * density(32) 
  rrt(033) = rrt(033) * density(03) * density(32) 
  rrt(034) = rrt(034) * density(03) * density(32) 
  rrt(035) = rrt(035) * density(03) * density(32) 
  rrt(036) = rrt(036) * density(03) * density(32) 
  rrt(037) = rrt(037) * density(03) * density(32) 
  rrt(038) = rrt(038) * density(03) * density(32) 
  rrt(039) = rrt(039) * density(03) * density(32) 
  rrt(040) = rrt(040) * density(03) * density(32) 
  rrt(041) = rrt(041) * density(03) * density(32) 
  rrt(042) = rrt(042) * density(29) * density(32) 
  rrt(043) = rrt(043) * density(02) * density(32) 
  rrt(044) = rrt(044) * density(02) * density(32) 
  rrt(045) = rrt(045) * density(02) * density(32) 
  rrt(046) = rrt(046) * density(02) * density(32) 
  rrt(047) = rrt(047) * density(02) * density(32) 
  rrt(048) = rrt(048) * density(02) * density(32) 
  rrt(049) = rrt(049) * density(02) * density(32) 
  rrt(050) = rrt(050) * density(02) * density(32) 
  rrt(051) = rrt(051) * density(02) * density(32) 
  rrt(052) = rrt(052) * density(02) * density(32) 
  rrt(053) = rrt(053) * density(02) * density(32) 
  rrt(054) = rrt(054) * density(02) * density(32) 
  rrt(055) = rrt(055) * density(02) * density(32) 
  rrt(056) = rrt(056) * density(02) * density(32) 
  rrt(057) = rrt(057) * density(02) * density(32) 
  rrt(058) = rrt(058) * density(02) * density(32) 
  rrt(059) = rrt(059) * density(02) * density(32) 
  rrt(060) = rrt(060) * density(02) * density(32) 
  rrt(061) = rrt(061) * density(02) * density(32) 
  rrt(062) = rrt(062) * density(02) * density(32) 
  rrt(063) = rrt(063) * density(02) * density(32) 
  rrt(064) = rrt(064) * density(02) * density(32) 
  rrt(065) = rrt(065) * density(02) * density(32) 
  rrt(066) = rrt(066) * density(02) * density(32) 
  rrt(067) = rrt(067) * density(02) * density(32) 
  rrt(068) = rrt(068) * density(28) * density(32) 
  rrt(069) = rrt(069) * density(02) * density(28)**2 
  rrt(070) = rrt(070) * density(03) * density(28)**2 
  rrt(071) = rrt(071) * density(28)**3 
  rrt(072) = rrt(072) * density(28)**2 * density(29) 
  rrt(073) = rrt(073) * density(02) * density(28)**2 
  rrt(074) = rrt(074) * density(03) * density(28)**2 
  rrt(075) = rrt(075) * density(28)**3 
  rrt(076) = rrt(076) * density(28)**2 * density(29) 
  rrt(077) = rrt(077) * density(02) * density(28)**2 
  rrt(078) = rrt(078) * density(03) * density(28)**2 
  rrt(079) = rrt(079) * density(03) * density(29)**2 
  rrt(080) = rrt(080) * density(02) * density(29)**2 
  rrt(081) = rrt(081) * density(02) * density(28) * density(29) 
  rrt(082) = rrt(082) * density(03) * density(28) * density(29) 
  rrt(083) = rrt(083) * density(02) * density(29) * density(30) 
  rrt(084) = rrt(084) * density(03) * density(29) * density(30) 
  rrt(085) = rrt(085) * density(02) * density(29) * density(31) 
  rrt(086) = rrt(086) * density(03) * density(29) * density(31) 
  rrt(087) = rrt(087) * density(02) * density(03) * density(30) 
  rrt(088) = rrt(088) * density(03)**2 * density(30) 
  rrt(089) = rrt(089) * density(02) * density(03) * density(28) 
  rrt(090) = rrt(090) * density(03)**2 * density(28) 
  rrt(091) = rrt(091) * density(29) * density(38) 
  rrt(092) = rrt(092) * density(02) * density(28) * density(34) 
  rrt(093) = rrt(093) * density(02) * density(33) * density(39) 
  rrt(094) = rrt(094) * density(03) * density(33) * density(39) 
  rrt(095) = rrt(095) * density(28) * density(33) * density(39) 
  rrt(096) = rrt(096) * density(29) * density(33) * density(39) 
  rrt(097) = rrt(097) * density(02) * density(33) * density(40) 
  rrt(098) = rrt(098) * density(03) * density(33) * density(40) 
  rrt(099) = rrt(099) * density(28) * density(33) * density(40) 
  rrt(100) = rrt(100) * density(29) * density(33) * density(40) 
  rrt(101) = rrt(101) * density(02) * density(33) * density(35) 
  rrt(102) = rrt(102) * density(03) * density(33) * density(35) 
  rrt(103) = rrt(103) * density(28) * density(33) * density(35) 
  rrt(104) = rrt(104) * density(29) * density(33) * density(35) 
  rrt(105) = rrt(105) * density(02) * density(33) * density(37) 
  rrt(106) = rrt(106) * density(03) * density(33) * density(37) 
  rrt(107) = rrt(107) * density(28) * density(33) * density(37) 
  rrt(108) = rrt(108) * density(29) * density(33) * density(37) 
  rrt(109) = rrt(109) * density(02) * density(33) * density(42) 
  rrt(110) = rrt(110) * density(03) * density(33) * density(42) 
  rrt(111) = rrt(111) * density(28) * density(33) * density(42) 
  rrt(112) = rrt(112) * density(29) * density(33) * density(42) 
  rrt(113) = rrt(113) * density(32) * density(39) 
  rrt(114) = rrt(114) * density(32) * density(40) 
  rrt(115) = rrt(115) * density(32) * density(40) 
  rrt(116) = rrt(116) * density(32) * density(35) 
  rrt(117) = rrt(117) * density(32) * density(35) 
  rrt(118) = rrt(118) * density(32) * density(35) 
  rrt(119) = rrt(119) * density(32) * density(36) 
  rrt(120) = rrt(120) * density(32) * density(37) 
  rrt(121) = rrt(121) * density(32) * density(37) 
  rrt(122) = rrt(122) * density(32) * density(42) 
  rrt(123) = rrt(123) * density(32) * density(34) 
  rrt(124) = rrt(124) * density(32) * density(38) 
  rrt(125) = rrt(125) * density(32) * density(41) 
  rrt(126) = rrt(126) * density(32) * density(43) 
  rrt(127) = rrt(127) * density(32) * density(43) 
  rrt(128) = rrt(128) * density(32) * density(44) 
  rrt(129) = rrt(129) * density(32) * density(44) 
  rrt(130) = rrt(130) * density(32) * density(45) 
  rrt(131) = rrt(131) * density(32) * density(45) 
  rrt(132) = rrt(132) * density(32) * density(45) 
  rrt(133) = rrt(133) * density(32) * density(42) 
  rrt(134) = rrt(134) * density(32)**2 * density(38) 
  rrt(135) = rrt(135) * density(32)**2 * density(34) 
  rrt(136) = rrt(136) * density(32)**2 * density(35) 
  rrt(137) = rrt(137) * density(32)**2 * density(39) 
  rrt(138) = rrt(138) * density(32) * density(36) 
  rrt(139) = rrt(139) * density(32) * density(36) 
  rrt(140) = rrt(140) * density(02) * density(32) * density(34) 
  rrt(141) = rrt(141) * density(02) * density(32) * density(35) 
  rrt(142) = rrt(142) * density(32) * density(41) 
  rrt(143) = rrt(143) * density(32) * density(43) 
  rrt(144) = rrt(144) * density(32) * density(43) 
  rrt(145) = rrt(145) * density(32) * density(44) 
  rrt(146) = rrt(146) * density(32) * density(44) 
  rrt(147) = rrt(147) * density(32) * density(45) 
  rrt(148) = rrt(148) * density(32) * density(45) 
  rrt(149) = rrt(149) * density(32) * density(42) 
  rrt(150) = rrt(150) * density(28) * density(30) 
  rrt(151) = rrt(151) * density(29) * density(30) 
  rrt(152) = rrt(152) * density(30)**2 
  rrt(153) = rrt(153) * density(30)**2 
  rrt(154) = rrt(154) * density(30)**2 
  rrt(155) = rrt(155) * density(29) * density(31) 
  rrt(156) = rrt(156) * density(28) * density(31) 
  rrt(157) = rrt(157) * density(28) * density(31) 
  rrt(158) = rrt(158) * density(30) * density(31) 
  rrt(159) = rrt(159) * density(03) * density(31) 
  rrt(160) = rrt(160) * density(01) * density(29) 
  rrt(161) = rrt(161) * density(31)**2 
  rrt(162) = rrt(162) * density(01) 
  rrt(163) = rrt(163) * density(01) 
  rrt(164) = rrt(164) * density(03) * density(28) 
  rrt(165) = rrt(165) * density(02) * density(29) 
  rrt(166) = rrt(166) * density(03) * density(30) 
  rrt(167) = rrt(167) * density(01) * density(30) 
  rrt(168) = rrt(168) * density(28) * density(31) 
  rrt(169) = rrt(169) * density(01) * density(10) 
  rrt(170) = rrt(170) * density(01) * density(11) 
  rrt(171) = rrt(171) * density(01) * density(12) 
  rrt(172) = rrt(172) * density(01) * density(13) 
  rrt(173) = rrt(173) * density(01) * density(14) 
  rrt(174) = rrt(174) * density(01) * density(15) 
  rrt(175) = rrt(175) * density(01) * density(16) 
  rrt(176) = rrt(176) * density(01) * density(17) 
  rrt(177) = rrt(177) * density(01) * density(39) 
  rrt(178) = rrt(178) * density(29) * density(39) 
  rrt(179) = rrt(179) * density(01) * density(22) 
  rrt(180) = rrt(180) * density(02) * density(24) 
  rrt(181) = rrt(181) * density(02) * density(24) 
  rrt(182) = rrt(182) * density(03) * density(23) 
  rrt(183) = rrt(183) * density(02) * density(23) 
  rrt(184) = rrt(184) * density(23) * density(28) 
  rrt(185) = rrt(185) * density(02) * density(23) 
  rrt(186) = rrt(186) * density(10) * density(23) 
  rrt(187) = rrt(187) * density(11) * density(23) 
  rrt(188) = rrt(188) * density(02) * density(25) 
  rrt(189) = rrt(189) * density(02) * density(26) 
  rrt(190) = rrt(190) * density(03) * density(26) 
  rrt(191) = rrt(191) * density(01) * density(26) 
  rrt(192) = rrt(192) * density(02) * density(27) 
  rrt(193) = rrt(193) * density(27) * density(28) 
  rrt(194) = rrt(194) * density(03) * density(27) 
  rrt(195) = rrt(195) * density(27) 
  rrt(196) = rrt(196) * density(26) 
  rrt(197) = rrt(197) * density(27) 
  rrt(198) = rrt(198) * density(33) * density(39) 
  rrt(199) = rrt(199) * density(33) * density(40) 
  rrt(200) = rrt(200) * density(33) * density(35) 
  rrt(201) = rrt(201) * density(33) * density(37) 
  rrt(202) = rrt(202) * density(33) * density(42) 
  rrt(203) = rrt(203) * density(01) * density(35) 
  rrt(204) = rrt(204) * density(03) * density(39) 
  rrt(205) = rrt(205) * density(01) * density(34) 
  rrt(206) = rrt(206) * density(03) * density(35) 
  rrt(207) = rrt(207) * density(02) * density(39) 
  rrt(208) = rrt(208) * density(02) * density(41) 
  rrt(209) = rrt(209) * density(01) * density(42) 
  rrt(210) = rrt(210) * density(01) * density(41) 
  rrt(211) = rrt(211) * density(01) * density(43) 
  rrt(212) = rrt(212) * density(01) * density(44) 
  rrt(213) = rrt(213) * density(22) * density(35) 
  rrt(214) = rrt(214) * density(28) * density(36) 
  rrt(215) = rrt(215) * density(02) * density(28) * density(35) 
  rrt(216) = rrt(216) * density(02)**2 * density(34) 
  rrt(217) = rrt(217) * density(02)**2 * density(35) 
  rrt(218) = rrt(218) * density(28) * density(37) 
  rrt(219) = rrt(219) * density(02) * density(37) 
  rrt(220) = rrt(220) * density(32) * density(34) 
  rrt(221) = rrt(221) * density(32) * density(35) 
  rrt(222) = rrt(222) * density(03) * density(24) 
  rrt(223) = rrt(223) * density(24) * density(29) 
  rrt(224) = rrt(224) * density(24) * density(28) 
  rrt(225) = rrt(225) * density(02) * density(24) 
  rrt(226) = rrt(226) * density(24)**2 
  rrt(227) = rrt(227) * density(24)**2 
  rrt(228) = rrt(228) * density(24) * density(29) 
  rrt(229) = rrt(229) * density(22) * density(24) 
  rrt(230) = rrt(230) * density(22) * density(28) 
  rrt(231) = rrt(231) * density(22) * density(28) 
  rrt(232) = rrt(232) * density(02) * density(22) 
  rrt(233) = rrt(233) * density(22)**2 
  rrt(234) = rrt(234) * density(22)**2 
  rrt(235) = rrt(235) * density(22)**2 
  rrt(236) = rrt(236) * density(22) * density(29) 
  rrt(237) = rrt(237) * density(03) * density(22) 
  rrt(238) = rrt(238) * density(01) * density(22) 
  rrt(239) = rrt(239) * density(22) * density(24) 
  rrt(240) = rrt(240) * density(22) * density(24) 
  rrt(241) = rrt(241) * density(15) * density(22) 
  rrt(242) = rrt(242) * density(16) * density(22) 
  rrt(243) = rrt(243) * density(17) * density(22) 
  rrt(244) = rrt(244) * density(22)**2 
  rrt(245) = rrt(245) * density(22) * density(29) 
  rrt(246) = rrt(246) * density(02) * density(23) 
  rrt(247) = rrt(247) * density(23) * density(29) 
  rrt(248) = rrt(248) * density(23) * density(28) 
  rrt(249) = rrt(249) * density(02) * density(23) 
  rrt(250) = rrt(250) * density(22) * density(23) 
  rrt(251) = rrt(251) * density(02) * density(25) 
  rrt(252) = rrt(252) * density(25) * density(28) 
  rrt(253) = rrt(253) * density(02) * density(25) 
  rrt(254) = rrt(254) * density(02) * density(25) 
  rrt(255) = rrt(255) * density(25) * density(29) 
  rrt(256) = rrt(256) * density(10) * density(28) 
  rrt(257) = rrt(257) * density(11) * density(28) 
  rrt(258) = rrt(258) * density(12) * density(28) 
  rrt(259) = rrt(259) * density(13) * density(28) 
  rrt(260) = rrt(260) * density(14) * density(28) 
  rrt(261) = rrt(261) * density(15) * density(28) 
  rrt(262) = rrt(262) * density(16) * density(28) 
  rrt(263) = rrt(263) * density(17) * density(28) 
  rrt(264) = rrt(264) * density(02) * density(10) 
  rrt(265) = rrt(265) * density(02) * density(11) 
  rrt(266) = rrt(266) * density(02) * density(12) 
  rrt(267) = rrt(267) * density(02) * density(13) 
  rrt(268) = rrt(268) * density(02) * density(14) 
  rrt(269) = rrt(269) * density(02) * density(15) 
  rrt(270) = rrt(270) * density(02) * density(16) 
  rrt(271) = rrt(271) * density(02) * density(17) 
  rrt(272) = rrt(272) * density(03) * density(10) 
  rrt(273) = rrt(273) * density(03) * density(11) 
  rrt(274) = rrt(274) * density(03) * density(12) 
  rrt(275) = rrt(275) * density(03) * density(13) 
  rrt(276) = rrt(276) * density(03) * density(14) 
  rrt(277) = rrt(277) * density(03) * density(15) 
  rrt(278) = rrt(278) * density(03) * density(16) 
  rrt(279) = rrt(279) * density(03) * density(17) 
  rrt(280) = rrt(280) * density(10) * density(29) 
  rrt(281) = rrt(281) * density(11) * density(29) 
  rrt(282) = rrt(282) * density(12) * density(29) 
  rrt(283) = rrt(283) * density(13) * density(29) 
  rrt(284) = rrt(284) * density(14) * density(29) 
  rrt(285) = rrt(285) * density(15) * density(29) 
  rrt(286) = rrt(286) * density(16) * density(29) 
  rrt(287) = rrt(287) * density(17) * density(29) 
  rrt(288) = rrt(288) * density(03) * density(07) 
  rrt(289) = rrt(289) * density(03) * density(08) 
  rrt(290) = rrt(290) * density(03) * density(09) 
  rrt(291) = rrt(291) * density(02) * density(07) 
  rrt(292) = rrt(292) * density(02) * density(08) 
  rrt(293) = rrt(293) * density(02) * density(09) 
  rrt(294) = rrt(294) * density(07) * density(29) 
  rrt(295) = rrt(295) * density(08) * density(29) 
  rrt(296) = rrt(296) * density(09) * density(29) 
  rrt(297) = rrt(297) * density(10)**2 
  rrt(298) = rrt(298) * density(10) * density(11) 
  rrt(299) = rrt(299) * density(10) * density(12) 
  rrt(300) = rrt(300) * density(10) * density(13) 
  rrt(301) = rrt(301) * density(10) * density(14) 
  rrt(302) = rrt(302) * density(10) * density(15) 
  rrt(303) = rrt(303) * density(10) * density(16) 
  rrt(304) = rrt(304) * density(02) * density(11) 
  rrt(305) = rrt(305) * density(11)**2 
  rrt(306) = rrt(306) * density(11) * density(12) 
  rrt(307) = rrt(307) * density(11) * density(13) 
  rrt(308) = rrt(308) * density(11) * density(14) 
  rrt(309) = rrt(309) * density(11) * density(15) 
  rrt(310) = rrt(310) * density(11) * density(16) 
  rrt(311) = rrt(311) * density(02) * density(12) 
  rrt(312) = rrt(312) * density(10) * density(12) 
  rrt(313) = rrt(313) * density(12)**2 
  rrt(314) = rrt(314) * density(12) * density(13) 
  rrt(315) = rrt(315) * density(12) * density(14) 
  rrt(316) = rrt(316) * density(12) * density(15) 
  rrt(317) = rrt(317) * density(12) * density(16) 
  rrt(318) = rrt(318) * density(02) * density(13) 
  rrt(319) = rrt(319) * density(10) * density(13) 
  rrt(320) = rrt(320) * density(11) * density(13) 
  rrt(321) = rrt(321) * density(13)**2 
  rrt(322) = rrt(322) * density(13) * density(14) 
  rrt(323) = rrt(323) * density(13) * density(15) 
  rrt(324) = rrt(324) * density(13) * density(16) 
  rrt(325) = rrt(325) * density(02) * density(14) 
  rrt(326) = rrt(326) * density(10) * density(14) 
  rrt(327) = rrt(327) * density(11) * density(14) 
  rrt(328) = rrt(328) * density(12) * density(14) 
  rrt(329) = rrt(329) * density(14)**2 
  rrt(330) = rrt(330) * density(14) * density(15) 
  rrt(331) = rrt(331) * density(14) * density(16) 
  rrt(332) = rrt(332) * density(02) * density(15) 
  rrt(333) = rrt(333) * density(10) * density(15) 
  rrt(334) = rrt(334) * density(11) * density(15) 
  rrt(335) = rrt(335) * density(12) * density(15) 
  rrt(336) = rrt(336) * density(13) * density(15) 
  rrt(337) = rrt(337) * density(15)**2 
  rrt(338) = rrt(338) * density(15) * density(16) 
  rrt(339) = rrt(339) * density(02) * density(16) 
  rrt(340) = rrt(340) * density(10) * density(16) 
  rrt(341) = rrt(341) * density(11) * density(16) 
  rrt(342) = rrt(342) * density(12) * density(16) 
  rrt(343) = rrt(343) * density(13) * density(16) 
  rrt(344) = rrt(344) * density(14) * density(16) 
  rrt(345) = rrt(345) * density(16)**2 
  rrt(346) = rrt(346) * density(02) * density(17) 
  rrt(347) = rrt(347) * density(10) * density(17) 
  rrt(348) = rrt(348) * density(11) * density(17) 
  rrt(349) = rrt(349) * density(12) * density(17) 
  rrt(350) = rrt(350) * density(13) * density(17) 
  rrt(351) = rrt(351) * density(14) * density(17) 
  rrt(352) = rrt(352) * density(15) * density(17) 
  rrt(353) = rrt(353) * density(07)**2 
  rrt(354) = rrt(354) * density(07) * density(08) 
  rrt(355) = rrt(355) * density(03) * density(08) 
  rrt(356) = rrt(356) * density(08)**2 
  rrt(357) = rrt(357) * density(03) * density(09) 
  rrt(358) = rrt(358) * density(07) * density(09) 
  rrt(359) = rrt(359) * density(02) * density(07) 
  rrt(360) = rrt(360) * density(07) * density(10) 
  rrt(361) = rrt(361) * density(07) * density(11) 
  rrt(362) = rrt(362) * density(07) * density(12) 
  rrt(363) = rrt(363) * density(07) * density(13) 
  rrt(364) = rrt(364) * density(07) * density(14) 
  rrt(365) = rrt(365) * density(07) * density(15) 
  rrt(366) = rrt(366) * density(07) * density(16) 
  rrt(367) = rrt(367) * density(02) * density(08) 
  rrt(368) = rrt(368) * density(08) * density(10) 
  rrt(369) = rrt(369) * density(08) * density(11) 
  rrt(370) = rrt(370) * density(08) * density(12) 
  rrt(371) = rrt(371) * density(08) * density(13) 
  rrt(372) = rrt(372) * density(08) * density(14) 
  rrt(373) = rrt(373) * density(08) * density(15) 
  rrt(374) = rrt(374) * density(08) * density(16) 
  rrt(375) = rrt(375) * density(02) * density(09) 
  rrt(376) = rrt(376) * density(09) * density(10) 
  rrt(377) = rrt(377) * density(09) * density(11) 
  rrt(378) = rrt(378) * density(09) * density(12) 
  rrt(379) = rrt(379) * density(09) * density(13) 
  rrt(380) = rrt(380) * density(09) * density(14) 
  rrt(381) = rrt(381) * density(09) * density(15) 
  rrt(382) = rrt(382) * density(09) * density(16) 
  rrt(383) = rrt(383) * density(03) * density(10) 
  rrt(384) = rrt(384) * density(03) * density(11) 
  rrt(385) = rrt(385) * density(03) * density(12) 
  rrt(386) = rrt(386) * density(03) * density(13) 
  rrt(387) = rrt(387) * density(03) * density(14) 
  rrt(388) = rrt(388) * density(03) * density(15) 
  rrt(389) = rrt(389) * density(03) * density(16) 
  rrt(390) = rrt(390) * density(03) * density(17) 
  rrt(391) = rrt(391) * density(07) * density(10) 
  rrt(392) = rrt(392) * density(07) * density(11) 
  rrt(393) = rrt(393) * density(07) * density(12) 
  rrt(394) = rrt(394) * density(07) * density(13) 
  rrt(395) = rrt(395) * density(07) * density(14) 
  rrt(396) = rrt(396) * density(07) * density(15) 
  rrt(397) = rrt(397) * density(07) * density(16) 
  rrt(398) = rrt(398) * density(07) * density(17) 
  rrt(399) = rrt(399) * density(08) * density(10) 
  rrt(400) = rrt(400) * density(08) * density(11) 
  rrt(401) = rrt(401) * density(08) * density(12) 
  rrt(402) = rrt(402) * density(08) * density(13) 
  rrt(403) = rrt(403) * density(08) * density(14) 
  rrt(404) = rrt(404) * density(08) * density(15) 
  rrt(405) = rrt(405) * density(08) * density(16) 
  rrt(406) = rrt(406) * density(08) * density(17) 
  rrt(407) = rrt(407) * density(02) * density(07) 
  rrt(408) = rrt(408) * density(07) * density(10) 
  rrt(409) = rrt(409) * density(07) * density(11) 
  rrt(410) = rrt(410) * density(07) * density(12) 
  rrt(411) = rrt(411) * density(07) * density(13) 
  rrt(412) = rrt(412) * density(07) * density(14) 
  rrt(413) = rrt(413) * density(07) * density(15) 
  rrt(414) = rrt(414) * density(02) * density(08) 
  rrt(415) = rrt(415) * density(08) * density(10) 
  rrt(416) = rrt(416) * density(08) * density(11) 
  rrt(417) = rrt(417) * density(08) * density(12) 
  rrt(418) = rrt(418) * density(08) * density(13) 
  rrt(419) = rrt(419) * density(08) * density(14) 
  rrt(420) = rrt(420) * density(08) * density(15) 
  rrt(421) = rrt(421) * density(02) * density(09) 
  rrt(422) = rrt(422) * density(09) * density(10) 
  rrt(423) = rrt(423) * density(09) * density(11) 
  rrt(424) = rrt(424) * density(09) * density(12) 
  rrt(425) = rrt(425) * density(09) * density(13) 
  rrt(426) = rrt(426) * density(09) * density(14) 
  rrt(427) = rrt(427) * density(09) * density(15) 
  rrt(428) = rrt(428) * density(03) * density(11) 
  rrt(429) = rrt(429) * density(03) * density(12) 
  rrt(430) = rrt(430) * density(03) * density(13) 
  rrt(431) = rrt(431) * density(03) * density(14) 
  rrt(432) = rrt(432) * density(03) * density(15) 
  rrt(433) = rrt(433) * density(03) * density(16) 
  rrt(434) = rrt(434) * density(03) * density(17) 
  rrt(435) = rrt(435) * density(07) * density(11) 
  rrt(436) = rrt(436) * density(07) * density(12) 
  rrt(437) = rrt(437) * density(07) * density(13) 
  rrt(438) = rrt(438) * density(07) * density(14) 
  rrt(439) = rrt(439) * density(07) * density(15) 
  rrt(440) = rrt(440) * density(07) * density(16) 
  rrt(441) = rrt(441) * density(07) * density(17) 
  rrt(442) = rrt(442) * density(08) * density(11) 
  rrt(443) = rrt(443) * density(08) * density(12) 
  rrt(444) = rrt(444) * density(08) * density(13) 
  rrt(445) = rrt(445) * density(08) * density(14) 
  rrt(446) = rrt(446) * density(08) * density(15) 
  rrt(447) = rrt(447) * density(08) * density(16) 
  rrt(448) = rrt(448) * density(08) * density(17) 
  rrt(449) = rrt(449) * density(23) 
  rrt(450) = rrt(450) * density(25) 
  rrt(451) = rrt(451) * density(22) 
  rrt(452) = rrt(452) * density(24) 
  rrt(453) = rrt(453) * density(17) 
  rrt(454) = rrt(454) * density(16) 
  rrt(455) = rrt(455) * density(15) 
  rrt(456) = rrt(456) * density(14) 
  rrt(457) = rrt(457) * density(13) 
  rrt(458) = rrt(458) * density(12) 
  rrt(459) = rrt(459) * density(11) 
  rrt(460) = rrt(460) * density(10) 
  rrt(461) = rrt(461) * density(21) 
  rrt(462) = rrt(462) * density(09) 
  rrt(463) = rrt(463) * density(08) 
  rrt(464) = rrt(464) * density(07) 
  rrt(465) = rrt(465) * density(28) * density(49) 
  rrt(466) = rrt(466) * density(29) * density(50) 
  ydot(01) = -rrt(001)-rrt(002)-rrt(003)-rrt(004)-rrt(005)-rrt(006)-rrt(007)-rrt(008)-rrt(009)-rrt(010)-rrt(011)-rrt(012)-rrt(013)&
             +rrt(085)+rrt(086)+rrt(087)+rrt(088)+rrt(132)+rrt(147)+rrt(158)+rrt(159)-rrt(160)+rrt(161)-rrt(162)-rrt(163)-rrt(167)&
             -rrt(169)-rrt(170)-rrt(171)-rrt(172)-rrt(173)-rrt(174)-rrt(175)-rrt(176)-rrt(177)-rrt(179)-rrt(191)-rrt(203)-rrt(205)&
             -rrt(209)-rrt(210)-rrt(211)-rrt(212) 
  ydot(02) = -rrt(043)-rrt(044)-rrt(045)-rrt(046)-rrt(047)-rrt(048)-rrt(049)-rrt(050)-rrt(051)-rrt(052)-rrt(053)-rrt(054)-rrt(055)&
             -rrt(056)-rrt(057)-rrt(058)-rrt(059)-rrt(060)-rrt(061)-rrt(062)-rrt(063)-rrt(064)-rrt(065)-rrt(066)-rrt(067)+rrt(077)&
             +rrt(078)+rrt(101)+rrt(102)+rrt(103)+rrt(104)+  2.d0 * rrt(105)+  2.d0 * rrt(106)+  2.d0 * rrt(107)+  2.d0 * rrt(108)&
             +rrt(109)+rrt(110)+rrt(111)+rrt(112)+rrt(119)+  2.d0 * rrt(120)+rrt(121)+rrt(122)+rrt(136)+rrt(149)+rrt(150)+rrt(152)&
             +rrt(154)+rrt(156)+rrt(157)-rrt(165)+rrt(169)+rrt(170)+rrt(171)+rrt(172)+rrt(173)+rrt(174)+rrt(175)+rrt(176)+rrt(179)&
             -rrt(185)-rrt(188)+rrt(200)+  2.d0 * rrt(201)+rrt(202)+rrt(203)-rrt(207)-rrt(208)+rrt(209)+rrt(214)-rrt(216)-rrt(217)&
             +  2.d0 * rrt(218)+rrt(219)+rrt(221)+rrt(222)+rrt(223)+rrt(224)+rrt(225)+rrt(226)+rrt(230)+rrt(231)+rrt(232)+rrt(233)&
             +rrt(234)+rrt(235)+rrt(236)+rrt(237)+rrt(238)+rrt(239)+rrt(241)+rrt(244)+rrt(246)+rrt(250)+rrt(253)+rrt(256)+rrt(264)&
             +rrt(272)+rrt(280)+rrt(297)+rrt(298)+rrt(299)+rrt(300)+rrt(301)+rrt(302)+rrt(303)-rrt(304)-rrt(311)-rrt(318)-rrt(325)&
             -rrt(332)-rrt(339)-rrt(346)-rrt(359)-rrt(367)-rrt(375)+rrt(383)+rrt(391)+rrt(399)-rrt(407)-rrt(414)-rrt(421)+rrt(428)&
             +rrt(435)+rrt(442)+rrt(451)+rrt(452)+rrt(460)+rrt(465) 
  ydot(03) = +rrt(004)+rrt(005)+rrt(013)+rrt(020)-rrt(024)-rrt(027)-rrt(028)-rrt(029)-rrt(030)-rrt(031)-rrt(032)-rrt(033)-rrt(034)&
             -rrt(035)-rrt(036)-rrt(037)-rrt(038)-rrt(039)-rrt(040)-rrt(041)+rrt(079)+rrt(080)-rrt(087)-rrt(088)-rrt(089)-rrt(090)&
             +rrt(093)+rrt(094)+rrt(095)+rrt(096)+  2.d0 * rrt(097)+  2.d0 * rrt(098)+  2.d0 * rrt(099)+  2.d0 * rrt(100)+rrt(109)&
             +rrt(110)+rrt(111)+rrt(112)+rrt(115)+rrt(130)+rrt(137)+rrt(151)+rrt(152)+rrt(155)+rrt(157)-rrt(159)+rrt(160)+rrt(163)&
             -rrt(164)-rrt(166)+rrt(177)+rrt(178)-rrt(190)-rrt(194)+rrt(199)+rrt(202)-rrt(204)+rrt(205)-rrt(206)-rrt(222)-rrt(237)&
             +rrt(288)+rrt(291)+rrt(294)+rrt(353)+rrt(354)-rrt(355)-rrt(357)+rrt(359)+rrt(360)+rrt(361)+rrt(362)+rrt(363)+rrt(364)&
             +rrt(365)+rrt(366)-rrt(383)-rrt(384)-rrt(385)-rrt(386)-rrt(387)-rrt(388)-rrt(389)-rrt(390)+rrt(407)+rrt(408)+rrt(409)&
             +rrt(410)+rrt(411)+rrt(412)+rrt(413)-rrt(428)-rrt(429)-rrt(430)-rrt(431)-rrt(432)-rrt(433)-rrt(434)+rrt(461)+rrt(464)&
             +rrt(466) 
  ydot(04) = +rrt(009)-rrt(014)-rrt(015)-rrt(016)+rrt(169)+rrt(170)+rrt(171)+rrt(172)+rrt(173)+rrt(174)+rrt(175)+rrt(176) 
  ydot(05) = +rrt(010) 
  ydot(06) = +rrt(011) 
  ydot(07) = +rrt(029)-rrt(288)+rrt(289)-rrt(291)+rrt(292)-rrt(294)+rrt(295)-  2.d0 * rrt(353)-rrt(354)+  2.d0 * rrt(355)+rrt(356)&
             +rrt(357)-rrt(358)-rrt(359)-rrt(360)-rrt(361)-rrt(362)-rrt(363)-rrt(364)-rrt(365)-rrt(366)+rrt(367)+rrt(368)+rrt(369)&
             +rrt(370)+rrt(371)+rrt(372)+rrt(373)+rrt(374)+rrt(383)+rrt(384)+rrt(385)+rrt(386)+rrt(387)+rrt(388)+rrt(389)+rrt(390)&
             -rrt(391)-rrt(392)-rrt(393)-rrt(394)-rrt(395)-rrt(396)-rrt(397)-rrt(398)-rrt(407)-rrt(408)-rrt(409)-rrt(410)-rrt(411)&
             -rrt(412)-rrt(413)+rrt(414)+rrt(415)+rrt(416)+rrt(417)+rrt(418)+rrt(419)+rrt(420)+rrt(428)+rrt(429)+rrt(430)+rrt(431)&
             +rrt(432)+rrt(433)+rrt(434)-rrt(435)-rrt(436)-rrt(437)-rrt(438)-rrt(439)-rrt(440)-rrt(441)+rrt(463)-rrt(464) 
  ydot(08) = +rrt(030)-rrt(289)+rrt(290)-rrt(292)+rrt(293)-rrt(295)+rrt(296)+rrt(353)-rrt(354)-rrt(355)-  2.d0 * rrt(356)+rrt(357)&
             +  2.d0 * rrt(358)-rrt(367)-rrt(368)-rrt(369)-rrt(370)-rrt(371)-rrt(372)-rrt(373)-rrt(374)+rrt(375)+rrt(376)+rrt(377)&
             +rrt(378)+rrt(379)+rrt(380)+rrt(381)+rrt(382)+rrt(391)+rrt(392)+rrt(393)+rrt(394)+rrt(395)+rrt(396)+rrt(397)+rrt(398)&
             -rrt(399)-rrt(400)-rrt(401)-rrt(402)-rrt(403)-rrt(404)-rrt(405)-rrt(406)-rrt(414)-rrt(415)-rrt(416)-rrt(417)-rrt(418)&
             -rrt(419)-rrt(420)+rrt(421)+rrt(422)+rrt(423)+rrt(424)+rrt(425)+rrt(426)+rrt(427)+rrt(435)+rrt(436)+rrt(437)+rrt(438)&
             +rrt(439)+rrt(440)+rrt(441)-rrt(442)-rrt(443)-rrt(444)-rrt(445)-rrt(446)-rrt(447)-rrt(448)+rrt(462)-rrt(463) 
  ydot(09) = +rrt(031)-rrt(290)-rrt(293)-rrt(296)+rrt(354)+rrt(356)-rrt(357)-rrt(358)-rrt(375)-rrt(376)-rrt(377)-rrt(378)-rrt(379)&
             -rrt(380)-rrt(381)-rrt(382)+rrt(399)+rrt(400)+rrt(401)+rrt(402)+rrt(403)+rrt(404)+rrt(405)+rrt(406)-rrt(421)-rrt(422)&
             -rrt(423)-rrt(424)-rrt(425)-rrt(426)-rrt(427)+rrt(442)+rrt(443)+rrt(444)+rrt(445)+rrt(446)+rrt(447)+rrt(448)-rrt(462) 
  ydot(10) = +rrt(043)+rrt(044)-rrt(169)-rrt(186)+rrt(242)-rrt(256)+rrt(257)-rrt(264)+rrt(265)-rrt(272)+rrt(273)-rrt(280)+rrt(281)&
             -  2.d0 * rrt(297)-rrt(298)-rrt(299)-rrt(300)-rrt(301)-rrt(302)-rrt(303)+  2.d0 * rrt(304)+rrt(305)+rrt(306)+rrt(307)&
             +rrt(308)+rrt(309)+rrt(310)+rrt(311)-rrt(312)+rrt(318)-rrt(319)+rrt(325)-rrt(326)+rrt(332)-rrt(333)+rrt(339)-rrt(340)&
             +rrt(346)-rrt(347)+rrt(359)-rrt(360)+rrt(367)-rrt(368)+rrt(375)-rrt(376)-rrt(383)+rrt(384)-rrt(391)+rrt(392)-rrt(399)&
             +rrt(400)-rrt(408)-rrt(415)-rrt(422)+rrt(429)+rrt(436)+rrt(443)+rrt(459)-rrt(460) 
  ydot(11) = +rrt(045)-rrt(170)-rrt(187)+rrt(243)-rrt(257)+rrt(258)-rrt(265)+rrt(266)-rrt(273)+rrt(274)-rrt(281)+rrt(282)+rrt(297)&
             -rrt(298)-rrt(304)-  2.d0 * rrt(305)-rrt(306)-rrt(307)-rrt(308)-rrt(309)-rrt(310)+rrt(311)+  2.d0 * rrt(312)+rrt(313)&
             +rrt(314)+rrt(315)+rrt(316)+rrt(317)+rrt(319)-rrt(320)+rrt(326)-rrt(327)+rrt(333)-rrt(334)+rrt(340)-rrt(341)+rrt(347)&
             -rrt(348)+rrt(360)-rrt(361)+rrt(368)-rrt(369)+rrt(376)-rrt(377)-rrt(384)+rrt(385)-rrt(392)+rrt(393)-rrt(400)+rrt(401)&
             +rrt(407)-rrt(409)+rrt(414)-rrt(416)+rrt(421)-rrt(423)-rrt(428)+rrt(430)-rrt(435)+rrt(437)-rrt(442)+rrt(444)+rrt(458)&
             -rrt(459) 
  ydot(12) = +rrt(046)-rrt(171)-rrt(258)+rrt(259)-rrt(266)+rrt(267)-rrt(274)+rrt(275)-rrt(282)+rrt(283)+rrt(298)-rrt(299)+rrt(305)&
             -rrt(306)-rrt(311)-rrt(312)-  2.d0 * rrt(313)-rrt(314)-rrt(315)-rrt(316)-rrt(317)+rrt(318)+rrt(319)+  2.d0 * rrt(320)&
             +rrt(321)+rrt(322)+rrt(323)+rrt(324)+rrt(327)-rrt(328)+rrt(334)-rrt(335)+rrt(341)-rrt(342)+rrt(348)-rrt(349)+rrt(361)&
             -rrt(362)+rrt(369)-rrt(370)+rrt(377)-rrt(378)-rrt(385)+rrt(386)-rrt(393)+rrt(394)-rrt(401)+rrt(402)+rrt(408)-rrt(410)&
             +rrt(415)-rrt(417)+rrt(422)-rrt(424)-rrt(429)+rrt(431)-rrt(436)+rrt(438)-rrt(443)+rrt(445)+rrt(457)-rrt(458) 
  ydot(13) = +rrt(047)-rrt(172)-rrt(259)+rrt(260)-rrt(267)+rrt(268)-rrt(275)+rrt(276)-rrt(283)+rrt(284)+rrt(299)-rrt(300)+rrt(306)&
             -rrt(307)+rrt(313)-rrt(314)-rrt(318)-rrt(319)-rrt(320)-  2.d0 * rrt(321)-rrt(322)-rrt(323)-rrt(324)+rrt(325)+rrt(326)&
             +rrt(327)+  2.d0 * rrt(328)+rrt(329)+rrt(330)+rrt(331)+rrt(335)-rrt(336)+rrt(342)-rrt(343)+rrt(349)-rrt(350)+rrt(362)&
             -rrt(363)+rrt(370)-rrt(371)+rrt(378)-rrt(379)-rrt(386)+rrt(387)-rrt(394)+rrt(395)-rrt(402)+rrt(403)+rrt(409)-rrt(411)&
             +rrt(416)-rrt(418)+rrt(423)-rrt(425)-rrt(430)+rrt(432)-rrt(437)+rrt(439)-rrt(444)+rrt(446)+rrt(456)-rrt(457) 
  ydot(14) = +rrt(048)-rrt(173)-rrt(260)+rrt(261)-rrt(268)+rrt(269)-rrt(276)+rrt(277)-rrt(284)+rrt(285)+rrt(300)-rrt(301)+rrt(307)&
             -rrt(308)+rrt(314)-rrt(315)+rrt(321)-rrt(322)-rrt(325)-rrt(326)-rrt(327)-rrt(328)-  2.d0 * rrt(329)-rrt(330)-rrt(331)&
             +rrt(332)+rrt(333)+rrt(334)+rrt(335)+  2.d0 * rrt(336)+rrt(337)+rrt(338)+rrt(343)-rrt(344)+rrt(350)-rrt(351)+rrt(363)&
             -rrt(364)+rrt(371)-rrt(372)+rrt(379)-rrt(380)-rrt(387)+rrt(388)-rrt(395)+rrt(396)-rrt(403)+rrt(404)+rrt(410)-rrt(412)&
             +rrt(417)-rrt(419)+rrt(424)-rrt(426)-rrt(431)+rrt(433)-rrt(438)+rrt(440)-rrt(445)+rrt(447)+rrt(455)-rrt(456) 
  ydot(15) = +rrt(049)-rrt(174)+rrt(185)-rrt(241)-rrt(261)+rrt(262)-rrt(269)+rrt(270)-rrt(277)+rrt(278)-rrt(285)+rrt(286)+rrt(301)&
             -rrt(302)+rrt(308)-rrt(309)+rrt(315)-rrt(316)+rrt(322)-rrt(323)+rrt(329)-rrt(330)-rrt(332)-rrt(333)-rrt(334)-rrt(335)&
             -rrt(336)-  2.d0 * rrt(337)-rrt(338)+rrt(339)+rrt(340)+rrt(341)+rrt(342)+rrt(343)+  2.d0 * rrt(344)+rrt(345)+rrt(351)&
             -rrt(352)+rrt(364)-rrt(365)+rrt(372)-rrt(373)+rrt(380)-rrt(381)-rrt(388)+rrt(389)-rrt(396)+rrt(397)-rrt(404)+rrt(405)&
             +rrt(411)-rrt(413)+rrt(418)-rrt(420)+rrt(425)-rrt(427)-rrt(432)+rrt(434)-rrt(439)+rrt(441)-rrt(446)+rrt(448)+rrt(454)&
             -rrt(455) 
  ydot(16) = +rrt(050)-rrt(175)+rrt(186)-rrt(242)-rrt(262)+rrt(263)-rrt(270)+rrt(271)-rrt(278)+rrt(279)-rrt(286)+rrt(287)+rrt(302)&
             -rrt(303)+rrt(309)-rrt(310)+rrt(316)-rrt(317)+rrt(323)-rrt(324)+rrt(330)-rrt(331)+rrt(337)-rrt(338)-rrt(339)-rrt(340)&
             -rrt(341)-rrt(342)-rrt(343)-rrt(344)-  2.d0 * rrt(345)+rrt(346)+rrt(347)+rrt(348)+rrt(349)+rrt(350)+rrt(351)&
             +  2.d0 * rrt(352)+rrt(365)-rrt(366)+rrt(373)-rrt(374)+rrt(381)-rrt(382)-rrt(389)+rrt(390)-rrt(397)+rrt(398)-rrt(405)&
             +rrt(406)+rrt(412)+rrt(419)+rrt(426)-rrt(433)-rrt(440)-rrt(447)+rrt(453)-rrt(454) 
  ydot(17) = +rrt(051)-rrt(176)+rrt(187)-rrt(243)-rrt(263)-rrt(271)-rrt(279)-rrt(287)+rrt(303)+rrt(310)+rrt(317)+rrt(324)+rrt(331)&
             +rrt(338)+rrt(345)-rrt(346)-rrt(347)-rrt(348)-rrt(349)-rrt(350)-rrt(351)-rrt(352)+rrt(366)+rrt(374)+rrt(382)-rrt(390)&
             -rrt(398)-rrt(406)+rrt(413)+rrt(420)+rrt(427)-rrt(434)-rrt(441)-rrt(448)-rrt(453) 
  ydot(18) = 0.0d0
  ydot(19) = 0.0d0
  ydot(20) = +rrt(001) 
  ydot(21) = +rrt(032)+rrt(033)+rrt(034)+rrt(035)+rrt(036)+rrt(037)+rrt(038)+rrt(039)-rrt(461) 
  ydot(22) = +rrt(052)+rrt(053)+rrt(054)+rrt(069)+rrt(070)+rrt(071)+rrt(072)+rrt(139)-rrt(179)+rrt(182)+rrt(183)+rrt(184)+rrt(185)&
             +rrt(186)+rrt(187)+rrt(188)-rrt(213)-rrt(229)-rrt(230)-rrt(231)-rrt(232)-  2.d0 * rrt(233)-  2.d0 * rrt(234)-rrt(235)&
             -rrt(236)-rrt(237)-rrt(238)-rrt(239)-rrt(240)-rrt(241)-rrt(242)-rrt(243)-  2.d0 * rrt(244)-rrt(245)-rrt(250)+rrt(449)&
             -rrt(451) 
  ydot(23) = +rrt(055)+rrt(056)+rrt(057)+rrt(073)+rrt(074)+rrt(075)+rrt(076)+rrt(138)+rrt(141)+rrt(180)-rrt(182)-rrt(183)-rrt(184)&
             -rrt(185)-rrt(186)-rrt(187)+rrt(188)+rrt(233)+rrt(241)+rrt(242)+rrt(243)-rrt(246)-rrt(247)-rrt(248)-rrt(249)-rrt(250)&
             +rrt(252)+rrt(254)-rrt(449)+rrt(450) 
  ydot(24) = +rrt(058)+rrt(059)+rrt(060)-rrt(180)-rrt(181)-rrt(222)-rrt(223)-rrt(224)-rrt(225)-  2.d0 * rrt(226)-  2.d0 * rrt(227)&
             -rrt(228)-rrt(229)-rrt(239)-rrt(240)+rrt(248)+rrt(251)-rrt(452) 
  ydot(25) = +rrt(061)+rrt(062)+rrt(063)+rrt(181)-rrt(188)+rrt(234)+rrt(249)+rrt(250)-rrt(251)-rrt(252)-rrt(253)-rrt(254)-rrt(255)&
             -rrt(450) 
  ydot(26) = +rrt(064)+rrt(066)+rrt(117)-rrt(189)-rrt(190)-rrt(191)+rrt(193)+rrt(195)-rrt(196) 
  ydot(27) = +rrt(067)+rrt(118)-rrt(192)-rrt(193)-rrt(194)-rrt(195)-rrt(197)+rrt(231) 
  ydot(28) = +rrt(020)+rrt(023)+rrt(064)+rrt(066)+rrt(067)-rrt(068)-  2.d0 * rrt(069)-  2.d0 * rrt(070)-  2.d0 * rrt(071)&
             -  2.d0 * rrt(072)-  2.d0 * rrt(073)-  2.d0 * rrt(074)-  2.d0 * rrt(075)-  2.d0 * rrt(076)-  2.d0 * rrt(077)&
             -  2.d0 * rrt(078)-rrt(081)-rrt(082)-rrt(089)-rrt(090)-rrt(092)+  2.d0 * rrt(116)+rrt(117)+rrt(118)+rrt(119)&
             +  2.d0 * rrt(121)+rrt(123)+rrt(125)+rrt(127)+rrt(133)+rrt(135)+rrt(138)+rrt(139)+rrt(140)+rrt(142)+rrt(144)-rrt(150)&
             +rrt(151)+rrt(153)-rrt(156)-rrt(157)+rrt(158)-rrt(164)+rrt(165)-rrt(168)+rrt(189)+rrt(192)+rrt(196)+rrt(197)+rrt(208)&
             +rrt(210)+rrt(213)-rrt(214)-rrt(215)-rrt(218)+rrt(220)+rrt(228)-rrt(231)+  2.d0 * rrt(244)+rrt(245)+rrt(247)+rrt(255)&
             -rrt(465) 
  ydot(29) = +rrt(003)+rrt(005)+rrt(012)+rrt(015)+  2.d0 * rrt(016)+rrt(018)+rrt(019)+rrt(022)+rrt(023)+rrt(024)+rrt(028)&
             +  2.d0 * rrt(040)+  2.d0 * rrt(041)-rrt(042)-  2.d0 * rrt(079)-  2.d0 * rrt(080)-rrt(081)-rrt(082)-rrt(083)-rrt(084)&
             -rrt(085)-rrt(086)-rrt(091)+rrt(093)+rrt(094)+rrt(095)+rrt(096)+rrt(101)+rrt(102)+rrt(103)+rrt(104)+rrt(105)+rrt(106)&
             +rrt(107)+rrt(108)+  2.d0 * rrt(113)+  3.d0 * rrt(114)+rrt(115)+rrt(122)+rrt(124)+rrt(125)+rrt(126)+  2.d0 * rrt(127)&
             +  2.d0 * rrt(128)+rrt(129)+  2.d0 * rrt(131)+rrt(132)+rrt(134)+rrt(142)+rrt(143)+  2.d0 * rrt(144)+  2.d0 * rrt(145)&
             +rrt(146)+rrt(147)+  2.d0 * rrt(148)+rrt(149)+rrt(150)-rrt(151)+  2.d0 * rrt(154)-rrt(155)+  2.d0 * rrt(156)+rrt(159)&
             -rrt(160)+rrt(162)+rrt(164)-rrt(165)+rrt(166)-rrt(178)+rrt(179)+rrt(190)+rrt(194)+  3.d0 * rrt(198)+  2.d0 * rrt(199)&
             +rrt(200)+rrt(201)+rrt(204)+rrt(206)+rrt(207)+  2.d0 * rrt(222)-rrt(228)+  2.d0 * rrt(237)-rrt(245)-rrt(247)-rrt(255)&
             -rrt(466) 
  ydot(30) = +rrt(007)+rrt(013)+rrt(016)+rrt(019)-rrt(021)-rrt(022)-rrt(023)+rrt(081)+rrt(082)-rrt(083)-rrt(084)-rrt(087)-rrt(088)&
             +rrt(126)+rrt(128)+rrt(133)+rrt(143)+rrt(145)-rrt(150)-rrt(151)-  2.d0 * rrt(152)-  2.d0 * rrt(153)-  2.d0 * rrt(154)&
             +rrt(155)-rrt(158)+rrt(161)+rrt(163)+rrt(164)+rrt(165)-rrt(166)-rrt(167)+  2.d0 * rrt(168)+rrt(190)+rrt(191)+rrt(194)&
             +rrt(211)+rrt(228)+rrt(245)+rrt(247)+rrt(255) 
  ydot(31) = +rrt(006)+rrt(008)+rrt(012)+rrt(015)-rrt(017)-rrt(018)-rrt(019)-rrt(020)+rrt(083)+rrt(084)-rrt(085)-rrt(086)+rrt(089)&
             +rrt(090)+rrt(129)+rrt(130)+rrt(131)+rrt(146)+rrt(148)+rrt(153)-rrt(155)-rrt(156)-rrt(157)-rrt(158)-rrt(159)+rrt(160)&
             -  2.d0 * rrt(161)+rrt(162)+rrt(166)+  2.d0 * rrt(167)-rrt(168)+rrt(179)+rrt(191)+rrt(212) 
  ydot(32) = +rrt(002)+rrt(003)+rrt(004)+rrt(005)+rrt(006)+rrt(007)-rrt(008)+rrt(014)+rrt(017)+rrt(018)+rrt(021)+rrt(022)-rrt(024)&
             +rrt(027)+rrt(028)+rrt(042)+rrt(065)+rrt(068)-rrt(113)-rrt(114)-rrt(115)-rrt(116)-rrt(117)-rrt(118)-rrt(119)-rrt(120)&
             -rrt(121)-rrt(122)-rrt(123)-rrt(124)-rrt(125)-rrt(126)-rrt(127)-rrt(128)-rrt(129)-rrt(130)-rrt(131)-rrt(132)-rrt(133)&
             -rrt(134)-rrt(135)-rrt(136)-rrt(137)-rrt(138)-rrt(139)-rrt(140)-rrt(141)-rrt(142)-rrt(143)-rrt(144)-rrt(145)-rrt(146)&
             -rrt(147)-rrt(148)-rrt(149)-rrt(220)-rrt(221)+rrt(226)+rrt(227)+rrt(229)+rrt(239)+rrt(240) 
  ydot(33) = +rrt(008)+rrt(024)-rrt(093)-rrt(094)-rrt(095)-rrt(096)-rrt(097)-rrt(098)-rrt(099)-rrt(100)-rrt(101)-rrt(102)-rrt(103)&
             -rrt(104)-rrt(105)-rrt(106)-rrt(107)-rrt(108)-rrt(109)-rrt(110)-rrt(111)-rrt(112)-rrt(198)-rrt(199)-rrt(200)-rrt(201)&
             -rrt(202) 
  ydot(34) = +rrt(005)+rrt(022)+rrt(068)-rrt(092)-rrt(123)-rrt(135)-rrt(140)-rrt(205)-rrt(216)+rrt(218)-rrt(220) 
  ydot(35) = +rrt(065)+rrt(092)-rrt(101)-rrt(102)-rrt(103)-rrt(104)-rrt(116)-rrt(117)-rrt(118)-rrt(136)-rrt(141)-rrt(200)-rrt(203)&
             -rrt(206)-rrt(213)+rrt(214)-rrt(215)-rrt(217)+rrt(219)-rrt(221)+rrt(226)+rrt(239) 
  ydot(36) = -rrt(119)-rrt(138)-rrt(139)+rrt(213)-rrt(214)+rrt(215)+rrt(216) 
  ydot(37) = -rrt(105)-rrt(106)-rrt(107)-rrt(108)-rrt(120)-rrt(121)-rrt(201)+rrt(217)-rrt(218)-rrt(219)+rrt(227)+rrt(229)+rrt(240) 
  ydot(38) = +rrt(006)+rrt(028)+rrt(042)-rrt(091)-rrt(124)-rrt(134)+rrt(178) 
  ydot(39) = +rrt(007)+rrt(027)+rrt(091)-rrt(093)-rrt(094)-rrt(095)-rrt(096)-rrt(113)-rrt(137)-rrt(177)-rrt(178)-rrt(198)-rrt(204)&
             -rrt(207) 
  ydot(40) = -rrt(097)-rrt(098)-rrt(099)-rrt(100)-rrt(114)-rrt(115)-rrt(199)+rrt(204) 
  ydot(41) = +rrt(004)+rrt(018)+rrt(021)-rrt(125)-rrt(142)-rrt(208)-rrt(210) 
  ydot(42) = -rrt(109)-rrt(110)-rrt(111)-rrt(112)-rrt(122)-rrt(133)-rrt(149)-rrt(202)+rrt(205)+rrt(206)+rrt(207)+rrt(208)-rrt(209) 
  ydot(43) = +rrt(003)+rrt(017)-rrt(126)-rrt(127)-rrt(143)-rrt(144)-rrt(211) 
  ydot(44) = +rrt(002)+rrt(014)-rrt(128)-rrt(129)-rrt(145)-rrt(146)+rrt(177)+rrt(203)-rrt(212) 
  ydot(45) = -rrt(130)-rrt(131)-rrt(132)-rrt(147)-rrt(148)+rrt(209)+rrt(210)+rrt(211)+rrt(212) 
  ydot(46) = 0.0d0
  ydot(47) = 0.0d0
  ydot(48) = 0.0d0
  ydot(49) = -rrt(465) 
  ydot(50) = -rrt(466) 
  ydot(51) = +rrt(465)+rrt(466) 
  if( ldensity_constant ) where( density_constant(:) ) ydot(1:species_max) = 0.0d0
  ydot(52) = 0.0d0
  if( lgas_heating ) then
    ydot(52) = ( ZDPlasKin_cfg(14)/k_B + ydot(52) ) / ( sum(density(1:species_max)) - density(species_electrons) ) &
            + eV_to_K * ZDPlasKin_cfg(11) * density(species_electrons)
    ydot(52) = ydot(52) * ZDPlasKin_cfg(13)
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
  if( lgas_heating ) ZDPlasKin_cfg(1) = y(52)
  density(:) = y(1:species_max)
  call ZDPlasKin_reac_rates(t)
  pd(01,01) = pd(01,01) - rrt(001) * density(32) 
  pd(01,32) = pd(01,32) - rrt(001) * density(01) 
  pd(20,01) = pd(20,01) + rrt(001) * density(32) 
  pd(20,32) = pd(20,32) + rrt(001) * density(01) 
  pd(01,01) = pd(01,01) - rrt(002) * density(32) 
  pd(01,32) = pd(01,32) - rrt(002) * density(01) 
  pd(32,01) = pd(32,01) + rrt(002) * density(32) 
  pd(32,32) = pd(32,32) + rrt(002) * density(01) 
  pd(44,01) = pd(44,01) + rrt(002) * density(32) 
  pd(44,32) = pd(44,32) + rrt(002) * density(01) 
  pd(01,01) = pd(01,01) - rrt(003) * density(32) 
  pd(01,32) = pd(01,32) - rrt(003) * density(01) 
  pd(29,01) = pd(29,01) + rrt(003) * density(32) 
  pd(29,32) = pd(29,32) + rrt(003) * density(01) 
  pd(32,01) = pd(32,01) + rrt(003) * density(32) 
  pd(32,32) = pd(32,32) + rrt(003) * density(01) 
  pd(43,01) = pd(43,01) + rrt(003) * density(32) 
  pd(43,32) = pd(43,32) + rrt(003) * density(01) 
  pd(01,01) = pd(01,01) - rrt(004) * density(32) 
  pd(01,32) = pd(01,32) - rrt(004) * density(01) 
  pd(03,01) = pd(03,01) + rrt(004) * density(32) 
  pd(03,32) = pd(03,32) + rrt(004) * density(01) 
  pd(32,01) = pd(32,01) + rrt(004) * density(32) 
  pd(32,32) = pd(32,32) + rrt(004) * density(01) 
  pd(41,01) = pd(41,01) + rrt(004) * density(32) 
  pd(41,32) = pd(41,32) + rrt(004) * density(01) 
  pd(01,01) = pd(01,01) - rrt(005) * density(32) 
  pd(01,32) = pd(01,32) - rrt(005) * density(01) 
  pd(03,01) = pd(03,01) + rrt(005) * density(32) 
  pd(03,32) = pd(03,32) + rrt(005) * density(01) 
  pd(29,01) = pd(29,01) + rrt(005) * density(32) 
  pd(29,32) = pd(29,32) + rrt(005) * density(01) 
  pd(32,01) = pd(32,01) + rrt(005) * density(32) 
  pd(32,32) = pd(32,32) + rrt(005) * density(01) 
  pd(34,01) = pd(34,01) + rrt(005) * density(32) 
  pd(34,32) = pd(34,32) + rrt(005) * density(01) 
  pd(01,01) = pd(01,01) - rrt(006) * density(32) 
  pd(01,32) = pd(01,32) - rrt(006) * density(01) 
  pd(31,01) = pd(31,01) + rrt(006) * density(32) 
  pd(31,32) = pd(31,32) + rrt(006) * density(01) 
  pd(32,01) = pd(32,01) + rrt(006) * density(32) 
  pd(32,32) = pd(32,32) + rrt(006) * density(01) 
  pd(38,01) = pd(38,01) + rrt(006) * density(32) 
  pd(38,32) = pd(38,32) + rrt(006) * density(01) 
  pd(01,01) = pd(01,01) - rrt(007) * density(32) 
  pd(01,32) = pd(01,32) - rrt(007) * density(01) 
  pd(30,01) = pd(30,01) + rrt(007) * density(32) 
  pd(30,32) = pd(30,32) + rrt(007) * density(01) 
  pd(32,01) = pd(32,01) + rrt(007) * density(32) 
  pd(32,32) = pd(32,32) + rrt(007) * density(01) 
  pd(39,01) = pd(39,01) + rrt(007) * density(32) 
  pd(39,32) = pd(39,32) + rrt(007) * density(01) 
  pd(01,01) = pd(01,01) - rrt(008) * density(32) 
  pd(01,32) = pd(01,32) - rrt(008) * density(01) 
  pd(31,01) = pd(31,01) + rrt(008) * density(32) 
  pd(31,32) = pd(31,32) + rrt(008) * density(01) 
  pd(32,01) = pd(32,01) - rrt(008) * density(32) 
  pd(32,32) = pd(32,32) - rrt(008) * density(01) 
  pd(33,01) = pd(33,01) + rrt(008) * density(32) 
  pd(33,32) = pd(33,32) + rrt(008) * density(01) 
  pd(01,01) = pd(01,01) - rrt(009) * density(32) 
  pd(01,32) = pd(01,32) - rrt(009) * density(01) 
  pd(04,01) = pd(04,01) + rrt(009) * density(32) 
  pd(04,32) = pd(04,32) + rrt(009) * density(01) 
  pd(01,01) = pd(01,01) - rrt(010) * density(32) 
  pd(01,32) = pd(01,32) - rrt(010) * density(01) 
  pd(05,01) = pd(05,01) + rrt(010) * density(32) 
  pd(05,32) = pd(05,32) + rrt(010) * density(01) 
  pd(01,01) = pd(01,01) - rrt(011) * density(32) 
  pd(01,32) = pd(01,32) - rrt(011) * density(01) 
  pd(06,01) = pd(06,01) + rrt(011) * density(32) 
  pd(06,32) = pd(06,32) + rrt(011) * density(01) 
  pd(01,01) = pd(01,01) - rrt(012) * density(32) 
  pd(01,32) = pd(01,32) - rrt(012) * density(01) 
  pd(29,01) = pd(29,01) + rrt(012) * density(32) 
  pd(29,32) = pd(29,32) + rrt(012) * density(01) 
  pd(31,01) = pd(31,01) + rrt(012) * density(32) 
  pd(31,32) = pd(31,32) + rrt(012) * density(01) 
  pd(01,01) = pd(01,01) - rrt(013) * density(32) 
  pd(01,32) = pd(01,32) - rrt(013) * density(01) 
  pd(03,01) = pd(03,01) + rrt(013) * density(32) 
  pd(03,32) = pd(03,32) + rrt(013) * density(01) 
  pd(30,01) = pd(30,01) + rrt(013) * density(32) 
  pd(30,32) = pd(30,32) + rrt(013) * density(01) 
  pd(04,04) = pd(04,04) - rrt(014) * density(32) 
  pd(04,32) = pd(04,32) - rrt(014) * density(04) 
  pd(32,04) = pd(32,04) + rrt(014) * density(32) 
  pd(32,32) = pd(32,32) + rrt(014) * density(04) 
  pd(44,04) = pd(44,04) + rrt(014) * density(32) 
  pd(44,32) = pd(44,32) + rrt(014) * density(04) 
  pd(04,04) = pd(04,04) - rrt(015) * density(32) 
  pd(04,32) = pd(04,32) - rrt(015) * density(04) 
  pd(29,04) = pd(29,04) + rrt(015) * density(32) 
  pd(29,32) = pd(29,32) + rrt(015) * density(04) 
  pd(31,04) = pd(31,04) + rrt(015) * density(32) 
  pd(31,32) = pd(31,32) + rrt(015) * density(04) 
  pd(04,04) = pd(04,04) - rrt(016) * density(32) 
  pd(04,32) = pd(04,32) - rrt(016) * density(04) 
  pd(29,04) = pd(29,04) + rrt(016) * density(32) * 2.0d0
  pd(29,32) = pd(29,32) + rrt(016) * density(04) * 2.0d0
  pd(30,04) = pd(30,04) + rrt(016) * density(32) 
  pd(30,32) = pd(30,32) + rrt(016) * density(04) 
  pd(31,31) = pd(31,31) - rrt(017) * density(32) 
  pd(31,32) = pd(31,32) - rrt(017) * density(31) 
  pd(32,31) = pd(32,31) + rrt(017) * density(32) 
  pd(32,32) = pd(32,32) + rrt(017) * density(31) 
  pd(43,31) = pd(43,31) + rrt(017) * density(32) 
  pd(43,32) = pd(43,32) + rrt(017) * density(31) 
  pd(29,31) = pd(29,31) + rrt(018) * density(32) 
  pd(29,32) = pd(29,32) + rrt(018) * density(31) 
  pd(31,31) = pd(31,31) - rrt(018) * density(32) 
  pd(31,32) = pd(31,32) - rrt(018) * density(31) 
  pd(32,31) = pd(32,31) + rrt(018) * density(32) 
  pd(32,32) = pd(32,32) + rrt(018) * density(31) 
  pd(41,31) = pd(41,31) + rrt(018) * density(32) 
  pd(41,32) = pd(41,32) + rrt(018) * density(31) 
  pd(29,31) = pd(29,31) + rrt(019) * density(32) 
  pd(29,32) = pd(29,32) + rrt(019) * density(31) 
  pd(30,31) = pd(30,31) + rrt(019) * density(32) 
  pd(30,32) = pd(30,32) + rrt(019) * density(31) 
  pd(31,31) = pd(31,31) - rrt(019) * density(32) 
  pd(31,32) = pd(31,32) - rrt(019) * density(31) 
  pd(03,31) = pd(03,31) + rrt(020) * density(32) 
  pd(03,32) = pd(03,32) + rrt(020) * density(31) 
  pd(28,31) = pd(28,31) + rrt(020) * density(32) 
  pd(28,32) = pd(28,32) + rrt(020) * density(31) 
  pd(31,31) = pd(31,31) - rrt(020) * density(32) 
  pd(31,32) = pd(31,32) - rrt(020) * density(31) 
  pd(30,30) = pd(30,30) - rrt(021) * density(32) 
  pd(30,32) = pd(30,32) - rrt(021) * density(30) 
  pd(32,30) = pd(32,30) + rrt(021) * density(32) 
  pd(32,32) = pd(32,32) + rrt(021) * density(30) 
  pd(41,30) = pd(41,30) + rrt(021) * density(32) 
  pd(41,32) = pd(41,32) + rrt(021) * density(30) 
  pd(29,30) = pd(29,30) + rrt(022) * density(32) 
  pd(29,32) = pd(29,32) + rrt(022) * density(30) 
  pd(30,30) = pd(30,30) - rrt(022) * density(32) 
  pd(30,32) = pd(30,32) - rrt(022) * density(30) 
  pd(32,30) = pd(32,30) + rrt(022) * density(32) 
  pd(32,32) = pd(32,32) + rrt(022) * density(30) 
  pd(34,30) = pd(34,30) + rrt(022) * density(32) 
  pd(34,32) = pd(34,32) + rrt(022) * density(30) 
  pd(28,30) = pd(28,30) + rrt(023) * density(32) 
  pd(28,32) = pd(28,32) + rrt(023) * density(30) 
  pd(29,30) = pd(29,30) + rrt(023) * density(32) 
  pd(29,32) = pd(29,32) + rrt(023) * density(30) 
  pd(30,30) = pd(30,30) - rrt(023) * density(32) 
  pd(30,32) = pd(30,32) - rrt(023) * density(30) 
  pd(03,03) = pd(03,03) - rrt(024) * density(32) 
  pd(03,32) = pd(03,32) - rrt(024) * density(03) 
  pd(29,03) = pd(29,03) + rrt(024) * density(32) 
  pd(29,32) = pd(29,32) + rrt(024) * density(03) 
  pd(32,03) = pd(32,03) - rrt(024) * density(32) 
  pd(32,32) = pd(32,32) - rrt(024) * density(03) 
  pd(33,03) = pd(33,03) + rrt(024) * density(32) 
  pd(33,32) = pd(33,32) + rrt(024) * density(03) 
  pd(03,03) = pd(03,03) - rrt(027) * density(32) 
  pd(03,32) = pd(03,32) - rrt(027) * density(03) 
  pd(32,03) = pd(32,03) + rrt(027) * density(32) 
  pd(32,32) = pd(32,32) + rrt(027) * density(03) 
  pd(39,03) = pd(39,03) + rrt(027) * density(32) 
  pd(39,32) = pd(39,32) + rrt(027) * density(03) 
  pd(03,03) = pd(03,03) - rrt(028) * density(32) 
  pd(03,32) = pd(03,32) - rrt(028) * density(03) 
  pd(29,03) = pd(29,03) + rrt(028) * density(32) 
  pd(29,32) = pd(29,32) + rrt(028) * density(03) 
  pd(32,03) = pd(32,03) + rrt(028) * density(32) 
  pd(32,32) = pd(32,32) + rrt(028) * density(03) 
  pd(38,03) = pd(38,03) + rrt(028) * density(32) 
  pd(38,32) = pd(38,32) + rrt(028) * density(03) 
  pd(03,03) = pd(03,03) - rrt(029) * density(32) 
  pd(03,32) = pd(03,32) - rrt(029) * density(03) 
  pd(07,03) = pd(07,03) + rrt(029) * density(32) 
  pd(07,32) = pd(07,32) + rrt(029) * density(03) 
  pd(03,03) = pd(03,03) - rrt(030) * density(32) 
  pd(03,32) = pd(03,32) - rrt(030) * density(03) 
  pd(08,03) = pd(08,03) + rrt(030) * density(32) 
  pd(08,32) = pd(08,32) + rrt(030) * density(03) 
  pd(03,03) = pd(03,03) - rrt(031) * density(32) 
  pd(03,32) = pd(03,32) - rrt(031) * density(03) 
  pd(09,03) = pd(09,03) + rrt(031) * density(32) 
  pd(09,32) = pd(09,32) + rrt(031) * density(03) 
  pd(03,03) = pd(03,03) - rrt(032) * density(32) 
  pd(03,32) = pd(03,32) - rrt(032) * density(03) 
  pd(21,03) = pd(21,03) + rrt(032) * density(32) 
  pd(21,32) = pd(21,32) + rrt(032) * density(03) 
  pd(03,03) = pd(03,03) - rrt(033) * density(32) 
  pd(03,32) = pd(03,32) - rrt(033) * density(03) 
  pd(21,03) = pd(21,03) + rrt(033) * density(32) 
  pd(21,32) = pd(21,32) + rrt(033) * density(03) 
  pd(03,03) = pd(03,03) - rrt(034) * density(32) 
  pd(03,32) = pd(03,32) - rrt(034) * density(03) 
  pd(21,03) = pd(21,03) + rrt(034) * density(32) 
  pd(21,32) = pd(21,32) + rrt(034) * density(03) 
  pd(03,03) = pd(03,03) - rrt(035) * density(32) 
  pd(03,32) = pd(03,32) - rrt(035) * density(03) 
  pd(21,03) = pd(21,03) + rrt(035) * density(32) 
  pd(21,32) = pd(21,32) + rrt(035) * density(03) 
  pd(03,03) = pd(03,03) - rrt(036) * density(32) 
  pd(03,32) = pd(03,32) - rrt(036) * density(03) 
  pd(21,03) = pd(21,03) + rrt(036) * density(32) 
  pd(21,32) = pd(21,32) + rrt(036) * density(03) 
  pd(03,03) = pd(03,03) - rrt(037) * density(32) 
  pd(03,32) = pd(03,32) - rrt(037) * density(03) 
  pd(21,03) = pd(21,03) + rrt(037) * density(32) 
  pd(21,32) = pd(21,32) + rrt(037) * density(03) 
  pd(03,03) = pd(03,03) - rrt(038) * density(32) 
  pd(03,32) = pd(03,32) - rrt(038) * density(03) 
  pd(21,03) = pd(21,03) + rrt(038) * density(32) 
  pd(21,32) = pd(21,32) + rrt(038) * density(03) 
  pd(03,03) = pd(03,03) - rrt(039) * density(32) 
  pd(03,32) = pd(03,32) - rrt(039) * density(03) 
  pd(21,03) = pd(21,03) + rrt(039) * density(32) 
  pd(21,32) = pd(21,32) + rrt(039) * density(03) 
  pd(03,03) = pd(03,03) - rrt(040) * density(32) 
  pd(03,32) = pd(03,32) - rrt(040) * density(03) 
  pd(29,03) = pd(29,03) + rrt(040) * density(32) * 2.0d0
  pd(29,32) = pd(29,32) + rrt(040) * density(03) * 2.0d0
  pd(03,03) = pd(03,03) - rrt(041) * density(32) 
  pd(03,32) = pd(03,32) - rrt(041) * density(03) 
  pd(29,03) = pd(29,03) + rrt(041) * density(32) * 2.0d0
  pd(29,32) = pd(29,32) + rrt(041) * density(03) * 2.0d0
  pd(29,29) = pd(29,29) - rrt(042) * density(32) 
  pd(29,32) = pd(29,32) - rrt(042) * density(29) 
  pd(32,29) = pd(32,29) + rrt(042) * density(32) 
  pd(32,32) = pd(32,32) + rrt(042) * density(29) 
  pd(38,29) = pd(38,29) + rrt(042) * density(32) 
  pd(38,32) = pd(38,32) + rrt(042) * density(29) 
  pd(02,02) = pd(02,02) - rrt(043) * density(32) 
  pd(02,32) = pd(02,32) - rrt(043) * density(02) 
  pd(10,02) = pd(10,02) + rrt(043) * density(32) 
  pd(10,32) = pd(10,32) + rrt(043) * density(02) 
  pd(02,02) = pd(02,02) - rrt(044) * density(32) 
  pd(02,32) = pd(02,32) - rrt(044) * density(02) 
  pd(10,02) = pd(10,02) + rrt(044) * density(32) 
  pd(10,32) = pd(10,32) + rrt(044) * density(02) 
  pd(02,02) = pd(02,02) - rrt(045) * density(32) 
  pd(02,32) = pd(02,32) - rrt(045) * density(02) 
  pd(11,02) = pd(11,02) + rrt(045) * density(32) 
  pd(11,32) = pd(11,32) + rrt(045) * density(02) 
  pd(02,02) = pd(02,02) - rrt(046) * density(32) 
  pd(02,32) = pd(02,32) - rrt(046) * density(02) 
  pd(12,02) = pd(12,02) + rrt(046) * density(32) 
  pd(12,32) = pd(12,32) + rrt(046) * density(02) 
  pd(02,02) = pd(02,02) - rrt(047) * density(32) 
  pd(02,32) = pd(02,32) - rrt(047) * density(02) 
  pd(13,02) = pd(13,02) + rrt(047) * density(32) 
  pd(13,32) = pd(13,32) + rrt(047) * density(02) 
  pd(02,02) = pd(02,02) - rrt(048) * density(32) 
  pd(02,32) = pd(02,32) - rrt(048) * density(02) 
  pd(14,02) = pd(14,02) + rrt(048) * density(32) 
  pd(14,32) = pd(14,32) + rrt(048) * density(02) 
  pd(02,02) = pd(02,02) - rrt(049) * density(32) 
  pd(02,32) = pd(02,32) - rrt(049) * density(02) 
  pd(15,02) = pd(15,02) + rrt(049) * density(32) 
  pd(15,32) = pd(15,32) + rrt(049) * density(02) 
  pd(02,02) = pd(02,02) - rrt(050) * density(32) 
  pd(02,32) = pd(02,32) - rrt(050) * density(02) 
  pd(16,02) = pd(16,02) + rrt(050) * density(32) 
  pd(16,32) = pd(16,32) + rrt(050) * density(02) 
  pd(02,02) = pd(02,02) - rrt(051) * density(32) 
  pd(02,32) = pd(02,32) - rrt(051) * density(02) 
  pd(17,02) = pd(17,02) + rrt(051) * density(32) 
  pd(17,32) = pd(17,32) + rrt(051) * density(02) 
  pd(02,02) = pd(02,02) - rrt(052) * density(32) 
  pd(02,32) = pd(02,32) - rrt(052) * density(02) 
  pd(22,02) = pd(22,02) + rrt(052) * density(32) 
  pd(22,32) = pd(22,32) + rrt(052) * density(02) 
  pd(02,02) = pd(02,02) - rrt(053) * density(32) 
  pd(02,32) = pd(02,32) - rrt(053) * density(02) 
  pd(22,02) = pd(22,02) + rrt(053) * density(32) 
  pd(22,32) = pd(22,32) + rrt(053) * density(02) 
  pd(02,02) = pd(02,02) - rrt(054) * density(32) 
  pd(02,32) = pd(02,32) - rrt(054) * density(02) 
  pd(22,02) = pd(22,02) + rrt(054) * density(32) 
  pd(22,32) = pd(22,32) + rrt(054) * density(02) 
  pd(02,02) = pd(02,02) - rrt(055) * density(32) 
  pd(02,32) = pd(02,32) - rrt(055) * density(02) 
  pd(23,02) = pd(23,02) + rrt(055) * density(32) 
  pd(23,32) = pd(23,32) + rrt(055) * density(02) 
  pd(02,02) = pd(02,02) - rrt(056) * density(32) 
  pd(02,32) = pd(02,32) - rrt(056) * density(02) 
  pd(23,02) = pd(23,02) + rrt(056) * density(32) 
  pd(23,32) = pd(23,32) + rrt(056) * density(02) 
  pd(02,02) = pd(02,02) - rrt(057) * density(32) 
  pd(02,32) = pd(02,32) - rrt(057) * density(02) 
  pd(23,02) = pd(23,02) + rrt(057) * density(32) 
  pd(23,32) = pd(23,32) + rrt(057) * density(02) 
  pd(02,02) = pd(02,02) - rrt(058) * density(32) 
  pd(02,32) = pd(02,32) - rrt(058) * density(02) 
  pd(24,02) = pd(24,02) + rrt(058) * density(32) 
  pd(24,32) = pd(24,32) + rrt(058) * density(02) 
  pd(02,02) = pd(02,02) - rrt(059) * density(32) 
  pd(02,32) = pd(02,32) - rrt(059) * density(02) 
  pd(24,02) = pd(24,02) + rrt(059) * density(32) 
  pd(24,32) = pd(24,32) + rrt(059) * density(02) 
  pd(02,02) = pd(02,02) - rrt(060) * density(32) 
  pd(02,32) = pd(02,32) - rrt(060) * density(02) 
  pd(24,02) = pd(24,02) + rrt(060) * density(32) 
  pd(24,32) = pd(24,32) + rrt(060) * density(02) 
  pd(02,02) = pd(02,02) - rrt(061) * density(32) 
  pd(02,32) = pd(02,32) - rrt(061) * density(02) 
  pd(25,02) = pd(25,02) + rrt(061) * density(32) 
  pd(25,32) = pd(25,32) + rrt(061) * density(02) 
  pd(02,02) = pd(02,02) - rrt(062) * density(32) 
  pd(02,32) = pd(02,32) - rrt(062) * density(02) 
  pd(25,02) = pd(25,02) + rrt(062) * density(32) 
  pd(25,32) = pd(25,32) + rrt(062) * density(02) 
  pd(02,02) = pd(02,02) - rrt(063) * density(32) 
  pd(02,32) = pd(02,32) - rrt(063) * density(02) 
  pd(25,02) = pd(25,02) + rrt(063) * density(32) 
  pd(25,32) = pd(25,32) + rrt(063) * density(02) 
  pd(02,02) = pd(02,02) - rrt(064) * density(32) 
  pd(02,32) = pd(02,32) - rrt(064) * density(02) 
  pd(26,02) = pd(26,02) + rrt(064) * density(32) 
  pd(26,32) = pd(26,32) + rrt(064) * density(02) 
  pd(28,02) = pd(28,02) + rrt(064) * density(32) 
  pd(28,32) = pd(28,32) + rrt(064) * density(02) 
  pd(02,02) = pd(02,02) - rrt(065) * density(32) 
  pd(02,32) = pd(02,32) - rrt(065) * density(02) 
  pd(32,02) = pd(32,02) + rrt(065) * density(32) 
  pd(32,32) = pd(32,32) + rrt(065) * density(02) 
  pd(35,02) = pd(35,02) + rrt(065) * density(32) 
  pd(35,32) = pd(35,32) + rrt(065) * density(02) 
  pd(02,02) = pd(02,02) - rrt(066) * density(32) 
  pd(02,32) = pd(02,32) - rrt(066) * density(02) 
  pd(26,02) = pd(26,02) + rrt(066) * density(32) 
  pd(26,32) = pd(26,32) + rrt(066) * density(02) 
  pd(28,02) = pd(28,02) + rrt(066) * density(32) 
  pd(28,32) = pd(28,32) + rrt(066) * density(02) 
  pd(02,02) = pd(02,02) - rrt(067) * density(32) 
  pd(02,32) = pd(02,32) - rrt(067) * density(02) 
  pd(27,02) = pd(27,02) + rrt(067) * density(32) 
  pd(27,32) = pd(27,32) + rrt(067) * density(02) 
  pd(28,02) = pd(28,02) + rrt(067) * density(32) 
  pd(28,32) = pd(28,32) + rrt(067) * density(02) 
  pd(28,28) = pd(28,28) - rrt(068) * density(32) 
  pd(28,32) = pd(28,32) - rrt(068) * density(28) 
  pd(32,28) = pd(32,28) + rrt(068) * density(32) 
  pd(32,32) = pd(32,32) + rrt(068) * density(28) 
  pd(34,28) = pd(34,28) + rrt(068) * density(32) 
  pd(34,32) = pd(34,32) + rrt(068) * density(28) 
  pd(22,02) = pd(22,02) + rrt(069) * density(28)**2 
  pd(22,28) = pd(22,28) + rrt(069) * density(02) * density(28) * 2.0d0
  pd(28,02) = pd(28,02) - rrt(069) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(069) * density(02) * density(28) * 4.0d0
  pd(22,03) = pd(22,03) + rrt(070) * density(28)**2 
  pd(22,28) = pd(22,28) + rrt(070) * density(03) * density(28) * 2.0d0
  pd(28,03) = pd(28,03) - rrt(070) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(070) * density(03) * density(28) * 4.0d0
  pd(22,28) = pd(22,28) + rrt(071) * density(28)**2 * 3.0d0
  pd(28,28) = pd(28,28) - rrt(071) * density(28)**2 * 6.0d0
  pd(22,28) = pd(22,28) + rrt(072) * density(28) * density(29) * 2.0d0
  pd(22,29) = pd(22,29) + rrt(072) * density(28)**2 
  pd(28,28) = pd(28,28) - rrt(072) * density(28) * density(29) * 4.0d0
  pd(28,29) = pd(28,29) - rrt(072) * density(28)**2 * 2.0d0
  pd(23,02) = pd(23,02) + rrt(073) * density(28)**2 
  pd(23,28) = pd(23,28) + rrt(073) * density(02) * density(28) * 2.0d0
  pd(28,02) = pd(28,02) - rrt(073) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(073) * density(02) * density(28) * 4.0d0
  pd(23,03) = pd(23,03) + rrt(074) * density(28)**2 
  pd(23,28) = pd(23,28) + rrt(074) * density(03) * density(28) * 2.0d0
  pd(28,03) = pd(28,03) - rrt(074) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(074) * density(03) * density(28) * 4.0d0
  pd(23,28) = pd(23,28) + rrt(075) * density(28)**2 * 3.0d0
  pd(28,28) = pd(28,28) - rrt(075) * density(28)**2 * 6.0d0
  pd(23,28) = pd(23,28) + rrt(076) * density(28) * density(29) * 2.0d0
  pd(23,29) = pd(23,29) + rrt(076) * density(28)**2 
  pd(28,28) = pd(28,28) - rrt(076) * density(28) * density(29) * 4.0d0
  pd(28,29) = pd(28,29) - rrt(076) * density(28)**2 * 2.0d0
  pd(02,02) = pd(02,02) + rrt(077) * density(28)**2 
  pd(02,28) = pd(02,28) + rrt(077) * density(02) * density(28) * 2.0d0
  pd(28,02) = pd(28,02) - rrt(077) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(077) * density(02) * density(28) * 4.0d0
  pd(02,03) = pd(02,03) + rrt(078) * density(28)**2 
  pd(02,28) = pd(02,28) + rrt(078) * density(03) * density(28) * 2.0d0
  pd(28,03) = pd(28,03) - rrt(078) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(078) * density(03) * density(28) * 4.0d0
  pd(03,03) = pd(03,03) + rrt(079) * density(29)**2 
  pd(03,29) = pd(03,29) + rrt(079) * density(03) * density(29) * 2.0d0
  pd(29,03) = pd(29,03) - rrt(079) * density(29)**2 * 2.0d0
  pd(29,29) = pd(29,29) - rrt(079) * density(03) * density(29) * 4.0d0
  pd(03,02) = pd(03,02) + rrt(080) * density(29)**2 
  pd(03,29) = pd(03,29) + rrt(080) * density(02) * density(29) * 2.0d0
  pd(29,02) = pd(29,02) - rrt(080) * density(29)**2 * 2.0d0
  pd(29,29) = pd(29,29) - rrt(080) * density(02) * density(29) * 4.0d0
  pd(28,02) = pd(28,02) - rrt(081) * density(28) * density(29) 
  pd(28,28) = pd(28,28) - rrt(081) * density(02) * density(29) 
  pd(28,29) = pd(28,29) - rrt(081) * density(02) * density(28) 
  pd(29,02) = pd(29,02) - rrt(081) * density(28) * density(29) 
  pd(29,28) = pd(29,28) - rrt(081) * density(02) * density(29) 
  pd(29,29) = pd(29,29) - rrt(081) * density(02) * density(28) 
  pd(30,02) = pd(30,02) + rrt(081) * density(28) * density(29) 
  pd(30,28) = pd(30,28) + rrt(081) * density(02) * density(29) 
  pd(30,29) = pd(30,29) + rrt(081) * density(02) * density(28) 
  pd(28,03) = pd(28,03) - rrt(082) * density(28) * density(29) 
  pd(28,28) = pd(28,28) - rrt(082) * density(03) * density(29) 
  pd(28,29) = pd(28,29) - rrt(082) * density(03) * density(28) 
  pd(29,03) = pd(29,03) - rrt(082) * density(28) * density(29) 
  pd(29,28) = pd(29,28) - rrt(082) * density(03) * density(29) 
  pd(29,29) = pd(29,29) - rrt(082) * density(03) * density(28) 
  pd(30,03) = pd(30,03) + rrt(082) * density(28) * density(29) 
  pd(30,28) = pd(30,28) + rrt(082) * density(03) * density(29) 
  pd(30,29) = pd(30,29) + rrt(082) * density(03) * density(28) 
  pd(29,02) = pd(29,02) - rrt(083) * density(29) * density(30) 
  pd(29,29) = pd(29,29) - rrt(083) * density(02) * density(30) 
  pd(29,30) = pd(29,30) - rrt(083) * density(02) * density(29) 
  pd(30,02) = pd(30,02) - rrt(083) * density(29) * density(30) 
  pd(30,29) = pd(30,29) - rrt(083) * density(02) * density(30) 
  pd(30,30) = pd(30,30) - rrt(083) * density(02) * density(29) 
  pd(31,02) = pd(31,02) + rrt(083) * density(29) * density(30) 
  pd(31,29) = pd(31,29) + rrt(083) * density(02) * density(30) 
  pd(31,30) = pd(31,30) + rrt(083) * density(02) * density(29) 
  pd(29,03) = pd(29,03) - rrt(084) * density(29) * density(30) 
  pd(29,29) = pd(29,29) - rrt(084) * density(03) * density(30) 
  pd(29,30) = pd(29,30) - rrt(084) * density(03) * density(29) 
  pd(30,03) = pd(30,03) - rrt(084) * density(29) * density(30) 
  pd(30,29) = pd(30,29) - rrt(084) * density(03) * density(30) 
  pd(30,30) = pd(30,30) - rrt(084) * density(03) * density(29) 
  pd(31,03) = pd(31,03) + rrt(084) * density(29) * density(30) 
  pd(31,29) = pd(31,29) + rrt(084) * density(03) * density(30) 
  pd(31,30) = pd(31,30) + rrt(084) * density(03) * density(29) 
  pd(01,02) = pd(01,02) + rrt(085) * density(29) * density(31) 
  pd(01,29) = pd(01,29) + rrt(085) * density(02) * density(31) 
  pd(01,31) = pd(01,31) + rrt(085) * density(02) * density(29) 
  pd(29,02) = pd(29,02) - rrt(085) * density(29) * density(31) 
  pd(29,29) = pd(29,29) - rrt(085) * density(02) * density(31) 
  pd(29,31) = pd(29,31) - rrt(085) * density(02) * density(29) 
  pd(31,02) = pd(31,02) - rrt(085) * density(29) * density(31) 
  pd(31,29) = pd(31,29) - rrt(085) * density(02) * density(31) 
  pd(31,31) = pd(31,31) - rrt(085) * density(02) * density(29) 
  pd(01,03) = pd(01,03) + rrt(086) * density(29) * density(31) 
  pd(01,29) = pd(01,29) + rrt(086) * density(03) * density(31) 
  pd(01,31) = pd(01,31) + rrt(086) * density(03) * density(29) 
  pd(29,03) = pd(29,03) - rrt(086) * density(29) * density(31) 
  pd(29,29) = pd(29,29) - rrt(086) * density(03) * density(31) 
  pd(29,31) = pd(29,31) - rrt(086) * density(03) * density(29) 
  pd(31,03) = pd(31,03) - rrt(086) * density(29) * density(31) 
  pd(31,29) = pd(31,29) - rrt(086) * density(03) * density(31) 
  pd(31,31) = pd(31,31) - rrt(086) * density(03) * density(29) 
  pd(01,02) = pd(01,02) + rrt(087) * density(03) * density(30) 
  pd(01,03) = pd(01,03) + rrt(087) * density(02) * density(30) 
  pd(01,30) = pd(01,30) + rrt(087) * density(02) * density(03) 
  pd(03,02) = pd(03,02) - rrt(087) * density(03) * density(30) 
  pd(03,03) = pd(03,03) - rrt(087) * density(02) * density(30) 
  pd(03,30) = pd(03,30) - rrt(087) * density(02) * density(03) 
  pd(30,02) = pd(30,02) - rrt(087) * density(03) * density(30) 
  pd(30,03) = pd(30,03) - rrt(087) * density(02) * density(30) 
  pd(30,30) = pd(30,30) - rrt(087) * density(02) * density(03) 
  pd(01,03) = pd(01,03) + rrt(088) * density(03) * density(30) * 2.0d0
  pd(01,30) = pd(01,30) + rrt(088) * density(03)**2 
  pd(03,03) = pd(03,03) - rrt(088) * density(03) * density(30) * 2.0d0
  pd(03,30) = pd(03,30) - rrt(088) * density(03)**2 
  pd(30,03) = pd(30,03) - rrt(088) * density(03) * density(30) * 2.0d0
  pd(30,30) = pd(30,30) - rrt(088) * density(03)**2 
  pd(03,02) = pd(03,02) - rrt(089) * density(03) * density(28) 
  pd(03,03) = pd(03,03) - rrt(089) * density(02) * density(28) 
  pd(03,28) = pd(03,28) - rrt(089) * density(02) * density(03) 
  pd(28,02) = pd(28,02) - rrt(089) * density(03) * density(28) 
  pd(28,03) = pd(28,03) - rrt(089) * density(02) * density(28) 
  pd(28,28) = pd(28,28) - rrt(089) * density(02) * density(03) 
  pd(31,02) = pd(31,02) + rrt(089) * density(03) * density(28) 
  pd(31,03) = pd(31,03) + rrt(089) * density(02) * density(28) 
  pd(31,28) = pd(31,28) + rrt(089) * density(02) * density(03) 
  pd(03,03) = pd(03,03) - rrt(090) * density(03) * density(28) * 2.0d0
  pd(03,28) = pd(03,28) - rrt(090) * density(03)**2 
  pd(28,03) = pd(28,03) - rrt(090) * density(03) * density(28) * 2.0d0
  pd(28,28) = pd(28,28) - rrt(090) * density(03)**2 
  pd(31,03) = pd(31,03) + rrt(090) * density(03) * density(28) * 2.0d0
  pd(31,28) = pd(31,28) + rrt(090) * density(03)**2 
  pd(29,29) = pd(29,29) - rrt(091) * density(38) 
  pd(29,38) = pd(29,38) - rrt(091) * density(29) 
  pd(38,29) = pd(38,29) - rrt(091) * density(38) 
  pd(38,38) = pd(38,38) - rrt(091) * density(29) 
  pd(39,29) = pd(39,29) + rrt(091) * density(38) 
  pd(39,38) = pd(39,38) + rrt(091) * density(29) 
  pd(28,02) = pd(28,02) - rrt(092) * density(28) * density(34) 
  pd(28,28) = pd(28,28) - rrt(092) * density(02) * density(34) 
  pd(28,34) = pd(28,34) - rrt(092) * density(02) * density(28) 
  pd(34,02) = pd(34,02) - rrt(092) * density(28) * density(34) 
  pd(34,28) = pd(34,28) - rrt(092) * density(02) * density(34) 
  pd(34,34) = pd(34,34) - rrt(092) * density(02) * density(28) 
  pd(35,02) = pd(35,02) + rrt(092) * density(28) * density(34) 
  pd(35,28) = pd(35,28) + rrt(092) * density(02) * density(34) 
  pd(35,34) = pd(35,34) + rrt(092) * density(02) * density(28) 
  pd(03,02) = pd(03,02) + rrt(093) * density(33) * density(39) 
  pd(03,33) = pd(03,33) + rrt(093) * density(02) * density(39) 
  pd(03,39) = pd(03,39) + rrt(093) * density(02) * density(33) 
  pd(29,02) = pd(29,02) + rrt(093) * density(33) * density(39) 
  pd(29,33) = pd(29,33) + rrt(093) * density(02) * density(39) 
  pd(29,39) = pd(29,39) + rrt(093) * density(02) * density(33) 
  pd(33,02) = pd(33,02) - rrt(093) * density(33) * density(39) 
  pd(33,33) = pd(33,33) - rrt(093) * density(02) * density(39) 
  pd(33,39) = pd(33,39) - rrt(093) * density(02) * density(33) 
  pd(39,02) = pd(39,02) - rrt(093) * density(33) * density(39) 
  pd(39,33) = pd(39,33) - rrt(093) * density(02) * density(39) 
  pd(39,39) = pd(39,39) - rrt(093) * density(02) * density(33) 
  pd(03,03) = pd(03,03) + rrt(094) * density(33) * density(39) 
  pd(03,33) = pd(03,33) + rrt(094) * density(03) * density(39) 
  pd(03,39) = pd(03,39) + rrt(094) * density(03) * density(33) 
  pd(29,03) = pd(29,03) + rrt(094) * density(33) * density(39) 
  pd(29,33) = pd(29,33) + rrt(094) * density(03) * density(39) 
  pd(29,39) = pd(29,39) + rrt(094) * density(03) * density(33) 
  pd(33,03) = pd(33,03) - rrt(094) * density(33) * density(39) 
  pd(33,33) = pd(33,33) - rrt(094) * density(03) * density(39) 
  pd(33,39) = pd(33,39) - rrt(094) * density(03) * density(33) 
  pd(39,03) = pd(39,03) - rrt(094) * density(33) * density(39) 
  pd(39,33) = pd(39,33) - rrt(094) * density(03) * density(39) 
  pd(39,39) = pd(39,39) - rrt(094) * density(03) * density(33) 
  pd(03,28) = pd(03,28) + rrt(095) * density(33) * density(39) 
  pd(03,33) = pd(03,33) + rrt(095) * density(28) * density(39) 
  pd(03,39) = pd(03,39) + rrt(095) * density(28) * density(33) 
  pd(29,28) = pd(29,28) + rrt(095) * density(33) * density(39) 
  pd(29,33) = pd(29,33) + rrt(095) * density(28) * density(39) 
  pd(29,39) = pd(29,39) + rrt(095) * density(28) * density(33) 
  pd(33,28) = pd(33,28) - rrt(095) * density(33) * density(39) 
  pd(33,33) = pd(33,33) - rrt(095) * density(28) * density(39) 
  pd(33,39) = pd(33,39) - rrt(095) * density(28) * density(33) 
  pd(39,28) = pd(39,28) - rrt(095) * density(33) * density(39) 
  pd(39,33) = pd(39,33) - rrt(095) * density(28) * density(39) 
  pd(39,39) = pd(39,39) - rrt(095) * density(28) * density(33) 
  pd(03,29) = pd(03,29) + rrt(096) * density(33) * density(39) 
  pd(03,33) = pd(03,33) + rrt(096) * density(29) * density(39) 
  pd(03,39) = pd(03,39) + rrt(096) * density(29) * density(33) 
  pd(29,29) = pd(29,29) + rrt(096) * density(33) * density(39) 
  pd(29,33) = pd(29,33) + rrt(096) * density(29) * density(39) 
  pd(29,39) = pd(29,39) + rrt(096) * density(29) * density(33) 
  pd(33,29) = pd(33,29) - rrt(096) * density(33) * density(39) 
  pd(33,33) = pd(33,33) - rrt(096) * density(29) * density(39) 
  pd(33,39) = pd(33,39) - rrt(096) * density(29) * density(33) 
  pd(39,29) = pd(39,29) - rrt(096) * density(33) * density(39) 
  pd(39,33) = pd(39,33) - rrt(096) * density(29) * density(39) 
  pd(39,39) = pd(39,39) - rrt(096) * density(29) * density(33) 
  pd(03,02) = pd(03,02) + rrt(097) * density(33) * density(40) * 2.0d0
  pd(03,33) = pd(03,33) + rrt(097) * density(02) * density(40) * 2.0d0
  pd(03,40) = pd(03,40) + rrt(097) * density(02) * density(33) * 2.0d0
  pd(33,02) = pd(33,02) - rrt(097) * density(33) * density(40) 
  pd(33,33) = pd(33,33) - rrt(097) * density(02) * density(40) 
  pd(33,40) = pd(33,40) - rrt(097) * density(02) * density(33) 
  pd(40,02) = pd(40,02) - rrt(097) * density(33) * density(40) 
  pd(40,33) = pd(40,33) - rrt(097) * density(02) * density(40) 
  pd(40,40) = pd(40,40) - rrt(097) * density(02) * density(33) 
  pd(03,03) = pd(03,03) + rrt(098) * density(33) * density(40) * 2.0d0
  pd(03,33) = pd(03,33) + rrt(098) * density(03) * density(40) * 2.0d0
  pd(03,40) = pd(03,40) + rrt(098) * density(03) * density(33) * 2.0d0
  pd(33,03) = pd(33,03) - rrt(098) * density(33) * density(40) 
  pd(33,33) = pd(33,33) - rrt(098) * density(03) * density(40) 
  pd(33,40) = pd(33,40) - rrt(098) * density(03) * density(33) 
  pd(40,03) = pd(40,03) - rrt(098) * density(33) * density(40) 
  pd(40,33) = pd(40,33) - rrt(098) * density(03) * density(40) 
  pd(40,40) = pd(40,40) - rrt(098) * density(03) * density(33) 
  pd(03,28) = pd(03,28) + rrt(099) * density(33) * density(40) * 2.0d0
  pd(03,33) = pd(03,33) + rrt(099) * density(28) * density(40) * 2.0d0
  pd(03,40) = pd(03,40) + rrt(099) * density(28) * density(33) * 2.0d0
  pd(33,28) = pd(33,28) - rrt(099) * density(33) * density(40) 
  pd(33,33) = pd(33,33) - rrt(099) * density(28) * density(40) 
  pd(33,40) = pd(33,40) - rrt(099) * density(28) * density(33) 
  pd(40,28) = pd(40,28) - rrt(099) * density(33) * density(40) 
  pd(40,33) = pd(40,33) - rrt(099) * density(28) * density(40) 
  pd(40,40) = pd(40,40) - rrt(099) * density(28) * density(33) 
  pd(03,29) = pd(03,29) + rrt(100) * density(33) * density(40) * 2.0d0
  pd(03,33) = pd(03,33) + rrt(100) * density(29) * density(40) * 2.0d0
  pd(03,40) = pd(03,40) + rrt(100) * density(29) * density(33) * 2.0d0
  pd(33,29) = pd(33,29) - rrt(100) * density(33) * density(40) 
  pd(33,33) = pd(33,33) - rrt(100) * density(29) * density(40) 
  pd(33,40) = pd(33,40) - rrt(100) * density(29) * density(33) 
  pd(40,29) = pd(40,29) - rrt(100) * density(33) * density(40) 
  pd(40,33) = pd(40,33) - rrt(100) * density(29) * density(40) 
  pd(40,40) = pd(40,40) - rrt(100) * density(29) * density(33) 
  pd(02,02) = pd(02,02) + rrt(101) * density(33) * density(35) 
  pd(02,33) = pd(02,33) + rrt(101) * density(02) * density(35) 
  pd(02,35) = pd(02,35) + rrt(101) * density(02) * density(33) 
  pd(29,02) = pd(29,02) + rrt(101) * density(33) * density(35) 
  pd(29,33) = pd(29,33) + rrt(101) * density(02) * density(35) 
  pd(29,35) = pd(29,35) + rrt(101) * density(02) * density(33) 
  pd(33,02) = pd(33,02) - rrt(101) * density(33) * density(35) 
  pd(33,33) = pd(33,33) - rrt(101) * density(02) * density(35) 
  pd(33,35) = pd(33,35) - rrt(101) * density(02) * density(33) 
  pd(35,02) = pd(35,02) - rrt(101) * density(33) * density(35) 
  pd(35,33) = pd(35,33) - rrt(101) * density(02) * density(35) 
  pd(35,35) = pd(35,35) - rrt(101) * density(02) * density(33) 
  pd(02,03) = pd(02,03) + rrt(102) * density(33) * density(35) 
  pd(02,33) = pd(02,33) + rrt(102) * density(03) * density(35) 
  pd(02,35) = pd(02,35) + rrt(102) * density(03) * density(33) 
  pd(29,03) = pd(29,03) + rrt(102) * density(33) * density(35) 
  pd(29,33) = pd(29,33) + rrt(102) * density(03) * density(35) 
  pd(29,35) = pd(29,35) + rrt(102) * density(03) * density(33) 
  pd(33,03) = pd(33,03) - rrt(102) * density(33) * density(35) 
  pd(33,33) = pd(33,33) - rrt(102) * density(03) * density(35) 
  pd(33,35) = pd(33,35) - rrt(102) * density(03) * density(33) 
  pd(35,03) = pd(35,03) - rrt(102) * density(33) * density(35) 
  pd(35,33) = pd(35,33) - rrt(102) * density(03) * density(35) 
  pd(35,35) = pd(35,35) - rrt(102) * density(03) * density(33) 
  pd(02,28) = pd(02,28) + rrt(103) * density(33) * density(35) 
  pd(02,33) = pd(02,33) + rrt(103) * density(28) * density(35) 
  pd(02,35) = pd(02,35) + rrt(103) * density(28) * density(33) 
  pd(29,28) = pd(29,28) + rrt(103) * density(33) * density(35) 
  pd(29,33) = pd(29,33) + rrt(103) * density(28) * density(35) 
  pd(29,35) = pd(29,35) + rrt(103) * density(28) * density(33) 
  pd(33,28) = pd(33,28) - rrt(103) * density(33) * density(35) 
  pd(33,33) = pd(33,33) - rrt(103) * density(28) * density(35) 
  pd(33,35) = pd(33,35) - rrt(103) * density(28) * density(33) 
  pd(35,28) = pd(35,28) - rrt(103) * density(33) * density(35) 
  pd(35,33) = pd(35,33) - rrt(103) * density(28) * density(35) 
  pd(35,35) = pd(35,35) - rrt(103) * density(28) * density(33) 
  pd(02,29) = pd(02,29) + rrt(104) * density(33) * density(35) 
  pd(02,33) = pd(02,33) + rrt(104) * density(29) * density(35) 
  pd(02,35) = pd(02,35) + rrt(104) * density(29) * density(33) 
  pd(29,29) = pd(29,29) + rrt(104) * density(33) * density(35) 
  pd(29,33) = pd(29,33) + rrt(104) * density(29) * density(35) 
  pd(29,35) = pd(29,35) + rrt(104) * density(29) * density(33) 
  pd(33,29) = pd(33,29) - rrt(104) * density(33) * density(35) 
  pd(33,33) = pd(33,33) - rrt(104) * density(29) * density(35) 
  pd(33,35) = pd(33,35) - rrt(104) * density(29) * density(33) 
  pd(35,29) = pd(35,29) - rrt(104) * density(33) * density(35) 
  pd(35,33) = pd(35,33) - rrt(104) * density(29) * density(35) 
  pd(35,35) = pd(35,35) - rrt(104) * density(29) * density(33) 
  pd(02,02) = pd(02,02) + rrt(105) * density(33) * density(37) * 2.0d0
  pd(02,33) = pd(02,33) + rrt(105) * density(02) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(105) * density(02) * density(33) * 2.0d0
  pd(29,02) = pd(29,02) + rrt(105) * density(33) * density(37) 
  pd(29,33) = pd(29,33) + rrt(105) * density(02) * density(37) 
  pd(29,37) = pd(29,37) + rrt(105) * density(02) * density(33) 
  pd(33,02) = pd(33,02) - rrt(105) * density(33) * density(37) 
  pd(33,33) = pd(33,33) - rrt(105) * density(02) * density(37) 
  pd(33,37) = pd(33,37) - rrt(105) * density(02) * density(33) 
  pd(37,02) = pd(37,02) - rrt(105) * density(33) * density(37) 
  pd(37,33) = pd(37,33) - rrt(105) * density(02) * density(37) 
  pd(37,37) = pd(37,37) - rrt(105) * density(02) * density(33) 
  pd(02,03) = pd(02,03) + rrt(106) * density(33) * density(37) * 2.0d0
  pd(02,33) = pd(02,33) + rrt(106) * density(03) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(106) * density(03) * density(33) * 2.0d0
  pd(29,03) = pd(29,03) + rrt(106) * density(33) * density(37) 
  pd(29,33) = pd(29,33) + rrt(106) * density(03) * density(37) 
  pd(29,37) = pd(29,37) + rrt(106) * density(03) * density(33) 
  pd(33,03) = pd(33,03) - rrt(106) * density(33) * density(37) 
  pd(33,33) = pd(33,33) - rrt(106) * density(03) * density(37) 
  pd(33,37) = pd(33,37) - rrt(106) * density(03) * density(33) 
  pd(37,03) = pd(37,03) - rrt(106) * density(33) * density(37) 
  pd(37,33) = pd(37,33) - rrt(106) * density(03) * density(37) 
  pd(37,37) = pd(37,37) - rrt(106) * density(03) * density(33) 
  pd(02,28) = pd(02,28) + rrt(107) * density(33) * density(37) * 2.0d0
  pd(02,33) = pd(02,33) + rrt(107) * density(28) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(107) * density(28) * density(33) * 2.0d0
  pd(29,28) = pd(29,28) + rrt(107) * density(33) * density(37) 
  pd(29,33) = pd(29,33) + rrt(107) * density(28) * density(37) 
  pd(29,37) = pd(29,37) + rrt(107) * density(28) * density(33) 
  pd(33,28) = pd(33,28) - rrt(107) * density(33) * density(37) 
  pd(33,33) = pd(33,33) - rrt(107) * density(28) * density(37) 
  pd(33,37) = pd(33,37) - rrt(107) * density(28) * density(33) 
  pd(37,28) = pd(37,28) - rrt(107) * density(33) * density(37) 
  pd(37,33) = pd(37,33) - rrt(107) * density(28) * density(37) 
  pd(37,37) = pd(37,37) - rrt(107) * density(28) * density(33) 
  pd(02,29) = pd(02,29) + rrt(108) * density(33) * density(37) * 2.0d0
  pd(02,33) = pd(02,33) + rrt(108) * density(29) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(108) * density(29) * density(33) * 2.0d0
  pd(29,29) = pd(29,29) + rrt(108) * density(33) * density(37) 
  pd(29,33) = pd(29,33) + rrt(108) * density(29) * density(37) 
  pd(29,37) = pd(29,37) + rrt(108) * density(29) * density(33) 
  pd(33,29) = pd(33,29) - rrt(108) * density(33) * density(37) 
  pd(33,33) = pd(33,33) - rrt(108) * density(29) * density(37) 
  pd(33,37) = pd(33,37) - rrt(108) * density(29) * density(33) 
  pd(37,29) = pd(37,29) - rrt(108) * density(33) * density(37) 
  pd(37,33) = pd(37,33) - rrt(108) * density(29) * density(37) 
  pd(37,37) = pd(37,37) - rrt(108) * density(29) * density(33) 
  pd(02,02) = pd(02,02) + rrt(109) * density(33) * density(42) 
  pd(02,33) = pd(02,33) + rrt(109) * density(02) * density(42) 
  pd(02,42) = pd(02,42) + rrt(109) * density(02) * density(33) 
  pd(03,02) = pd(03,02) + rrt(109) * density(33) * density(42) 
  pd(03,33) = pd(03,33) + rrt(109) * density(02) * density(42) 
  pd(03,42) = pd(03,42) + rrt(109) * density(02) * density(33) 
  pd(33,02) = pd(33,02) - rrt(109) * density(33) * density(42) 
  pd(33,33) = pd(33,33) - rrt(109) * density(02) * density(42) 
  pd(33,42) = pd(33,42) - rrt(109) * density(02) * density(33) 
  pd(42,02) = pd(42,02) - rrt(109) * density(33) * density(42) 
  pd(42,33) = pd(42,33) - rrt(109) * density(02) * density(42) 
  pd(42,42) = pd(42,42) - rrt(109) * density(02) * density(33) 
  pd(02,03) = pd(02,03) + rrt(110) * density(33) * density(42) 
  pd(02,33) = pd(02,33) + rrt(110) * density(03) * density(42) 
  pd(02,42) = pd(02,42) + rrt(110) * density(03) * density(33) 
  pd(03,03) = pd(03,03) + rrt(110) * density(33) * density(42) 
  pd(03,33) = pd(03,33) + rrt(110) * density(03) * density(42) 
  pd(03,42) = pd(03,42) + rrt(110) * density(03) * density(33) 
  pd(33,03) = pd(33,03) - rrt(110) * density(33) * density(42) 
  pd(33,33) = pd(33,33) - rrt(110) * density(03) * density(42) 
  pd(33,42) = pd(33,42) - rrt(110) * density(03) * density(33) 
  pd(42,03) = pd(42,03) - rrt(110) * density(33) * density(42) 
  pd(42,33) = pd(42,33) - rrt(110) * density(03) * density(42) 
  pd(42,42) = pd(42,42) - rrt(110) * density(03) * density(33) 
  pd(02,28) = pd(02,28) + rrt(111) * density(33) * density(42) 
  pd(02,33) = pd(02,33) + rrt(111) * density(28) * density(42) 
  pd(02,42) = pd(02,42) + rrt(111) * density(28) * density(33) 
  pd(03,28) = pd(03,28) + rrt(111) * density(33) * density(42) 
  pd(03,33) = pd(03,33) + rrt(111) * density(28) * density(42) 
  pd(03,42) = pd(03,42) + rrt(111) * density(28) * density(33) 
  pd(33,28) = pd(33,28) - rrt(111) * density(33) * density(42) 
  pd(33,33) = pd(33,33) - rrt(111) * density(28) * density(42) 
  pd(33,42) = pd(33,42) - rrt(111) * density(28) * density(33) 
  pd(42,28) = pd(42,28) - rrt(111) * density(33) * density(42) 
  pd(42,33) = pd(42,33) - rrt(111) * density(28) * density(42) 
  pd(42,42) = pd(42,42) - rrt(111) * density(28) * density(33) 
  pd(02,29) = pd(02,29) + rrt(112) * density(33) * density(42) 
  pd(02,33) = pd(02,33) + rrt(112) * density(29) * density(42) 
  pd(02,42) = pd(02,42) + rrt(112) * density(29) * density(33) 
  pd(03,29) = pd(03,29) + rrt(112) * density(33) * density(42) 
  pd(03,33) = pd(03,33) + rrt(112) * density(29) * density(42) 
  pd(03,42) = pd(03,42) + rrt(112) * density(29) * density(33) 
  pd(33,29) = pd(33,29) - rrt(112) * density(33) * density(42) 
  pd(33,33) = pd(33,33) - rrt(112) * density(29) * density(42) 
  pd(33,42) = pd(33,42) - rrt(112) * density(29) * density(33) 
  pd(42,29) = pd(42,29) - rrt(112) * density(33) * density(42) 
  pd(42,33) = pd(42,33) - rrt(112) * density(29) * density(42) 
  pd(42,42) = pd(42,42) - rrt(112) * density(29) * density(33) 
  pd(29,32) = pd(29,32) + rrt(113) * density(39) * 2.0d0
  pd(29,39) = pd(29,39) + rrt(113) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(113) * density(39) 
  pd(32,39) = pd(32,39) - rrt(113) * density(32) 
  pd(39,32) = pd(39,32) - rrt(113) * density(39) 
  pd(39,39) = pd(39,39) - rrt(113) * density(32) 
  pd(29,32) = pd(29,32) + rrt(114) * density(40) * 3.0d0
  pd(29,40) = pd(29,40) + rrt(114) * density(32) * 3.0d0
  pd(32,32) = pd(32,32) - rrt(114) * density(40) 
  pd(32,40) = pd(32,40) - rrt(114) * density(32) 
  pd(40,32) = pd(40,32) - rrt(114) * density(40) 
  pd(40,40) = pd(40,40) - rrt(114) * density(32) 
  pd(03,32) = pd(03,32) + rrt(115) * density(40) 
  pd(03,40) = pd(03,40) + rrt(115) * density(32) 
  pd(29,32) = pd(29,32) + rrt(115) * density(40) 
  pd(29,40) = pd(29,40) + rrt(115) * density(32) 
  pd(32,32) = pd(32,32) - rrt(115) * density(40) 
  pd(32,40) = pd(32,40) - rrt(115) * density(32) 
  pd(40,32) = pd(40,32) - rrt(115) * density(40) 
  pd(40,40) = pd(40,40) - rrt(115) * density(32) 
  pd(28,32) = pd(28,32) + rrt(116) * density(35) * 2.0d0
  pd(28,35) = pd(28,35) + rrt(116) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(116) * density(35) 
  pd(32,35) = pd(32,35) - rrt(116) * density(32) 
  pd(35,32) = pd(35,32) - rrt(116) * density(35) 
  pd(35,35) = pd(35,35) - rrt(116) * density(32) 
  pd(26,32) = pd(26,32) + rrt(117) * density(35) 
  pd(26,35) = pd(26,35) + rrt(117) * density(32) 
  pd(28,32) = pd(28,32) + rrt(117) * density(35) 
  pd(28,35) = pd(28,35) + rrt(117) * density(32) 
  pd(32,32) = pd(32,32) - rrt(117) * density(35) 
  pd(32,35) = pd(32,35) - rrt(117) * density(32) 
  pd(35,32) = pd(35,32) - rrt(117) * density(35) 
  pd(35,35) = pd(35,35) - rrt(117) * density(32) 
  pd(27,32) = pd(27,32) + rrt(118) * density(35) 
  pd(27,35) = pd(27,35) + rrt(118) * density(32) 
  pd(28,32) = pd(28,32) + rrt(118) * density(35) 
  pd(28,35) = pd(28,35) + rrt(118) * density(32) 
  pd(32,32) = pd(32,32) - rrt(118) * density(35) 
  pd(32,35) = pd(32,35) - rrt(118) * density(32) 
  pd(35,32) = pd(35,32) - rrt(118) * density(35) 
  pd(35,35) = pd(35,35) - rrt(118) * density(32) 
  pd(02,32) = pd(02,32) + rrt(119) * density(36) 
  pd(02,36) = pd(02,36) + rrt(119) * density(32) 
  pd(28,32) = pd(28,32) + rrt(119) * density(36) 
  pd(28,36) = pd(28,36) + rrt(119) * density(32) 
  pd(32,32) = pd(32,32) - rrt(119) * density(36) 
  pd(32,36) = pd(32,36) - rrt(119) * density(32) 
  pd(36,32) = pd(36,32) - rrt(119) * density(36) 
  pd(36,36) = pd(36,36) - rrt(119) * density(32) 
  pd(02,32) = pd(02,32) + rrt(120) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(120) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(120) * density(37) 
  pd(32,37) = pd(32,37) - rrt(120) * density(32) 
  pd(37,32) = pd(37,32) - rrt(120) * density(37) 
  pd(37,37) = pd(37,37) - rrt(120) * density(32) 
  pd(02,32) = pd(02,32) + rrt(121) * density(37) 
  pd(02,37) = pd(02,37) + rrt(121) * density(32) 
  pd(28,32) = pd(28,32) + rrt(121) * density(37) * 2.0d0
  pd(28,37) = pd(28,37) + rrt(121) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(121) * density(37) 
  pd(32,37) = pd(32,37) - rrt(121) * density(32) 
  pd(37,32) = pd(37,32) - rrt(121) * density(37) 
  pd(37,37) = pd(37,37) - rrt(121) * density(32) 
  pd(02,32) = pd(02,32) + rrt(122) * density(42) 
  pd(02,42) = pd(02,42) + rrt(122) * density(32) 
  pd(29,32) = pd(29,32) + rrt(122) * density(42) 
  pd(29,42) = pd(29,42) + rrt(122) * density(32) 
  pd(32,32) = pd(32,32) - rrt(122) * density(42) 
  pd(32,42) = pd(32,42) - rrt(122) * density(32) 
  pd(42,32) = pd(42,32) - rrt(122) * density(42) 
  pd(42,42) = pd(42,42) - rrt(122) * density(32) 
  pd(28,32) = pd(28,32) + rrt(123) * density(34) 
  pd(28,34) = pd(28,34) + rrt(123) * density(32) 
  pd(32,32) = pd(32,32) - rrt(123) * density(34) 
  pd(32,34) = pd(32,34) - rrt(123) * density(32) 
  pd(34,32) = pd(34,32) - rrt(123) * density(34) 
  pd(34,34) = pd(34,34) - rrt(123) * density(32) 
  pd(29,32) = pd(29,32) + rrt(124) * density(38) 
  pd(29,38) = pd(29,38) + rrt(124) * density(32) 
  pd(32,32) = pd(32,32) - rrt(124) * density(38) 
  pd(32,38) = pd(32,38) - rrt(124) * density(32) 
  pd(38,32) = pd(38,32) - rrt(124) * density(38) 
  pd(38,38) = pd(38,38) - rrt(124) * density(32) 
  pd(28,32) = pd(28,32) + rrt(125) * density(41) 
  pd(28,41) = pd(28,41) + rrt(125) * density(32) 
  pd(29,32) = pd(29,32) + rrt(125) * density(41) 
  pd(29,41) = pd(29,41) + rrt(125) * density(32) 
  pd(32,32) = pd(32,32) - rrt(125) * density(41) 
  pd(32,41) = pd(32,41) - rrt(125) * density(32) 
  pd(41,32) = pd(41,32) - rrt(125) * density(41) 
  pd(41,41) = pd(41,41) - rrt(125) * density(32) 
  pd(29,32) = pd(29,32) + rrt(126) * density(43) 
  pd(29,43) = pd(29,43) + rrt(126) * density(32) 
  pd(30,32) = pd(30,32) + rrt(126) * density(43) 
  pd(30,43) = pd(30,43) + rrt(126) * density(32) 
  pd(32,32) = pd(32,32) - rrt(126) * density(43) 
  pd(32,43) = pd(32,43) - rrt(126) * density(32) 
  pd(43,32) = pd(43,32) - rrt(126) * density(43) 
  pd(43,43) = pd(43,43) - rrt(126) * density(32) 
  pd(28,32) = pd(28,32) + rrt(127) * density(43) 
  pd(28,43) = pd(28,43) + rrt(127) * density(32) 
  pd(29,32) = pd(29,32) + rrt(127) * density(43) * 2.0d0
  pd(29,43) = pd(29,43) + rrt(127) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(127) * density(43) 
  pd(32,43) = pd(32,43) - rrt(127) * density(32) 
  pd(43,32) = pd(43,32) - rrt(127) * density(43) 
  pd(43,43) = pd(43,43) - rrt(127) * density(32) 
  pd(29,32) = pd(29,32) + rrt(128) * density(44) * 2.0d0
  pd(29,44) = pd(29,44) + rrt(128) * density(32) * 2.0d0
  pd(30,32) = pd(30,32) + rrt(128) * density(44) 
  pd(30,44) = pd(30,44) + rrt(128) * density(32) 
  pd(32,32) = pd(32,32) - rrt(128) * density(44) 
  pd(32,44) = pd(32,44) - rrt(128) * density(32) 
  pd(44,32) = pd(44,32) - rrt(128) * density(44) 
  pd(44,44) = pd(44,44) - rrt(128) * density(32) 
  pd(29,32) = pd(29,32) + rrt(129) * density(44) 
  pd(29,44) = pd(29,44) + rrt(129) * density(32) 
  pd(31,32) = pd(31,32) + rrt(129) * density(44) 
  pd(31,44) = pd(31,44) + rrt(129) * density(32) 
  pd(32,32) = pd(32,32) - rrt(129) * density(44) 
  pd(32,44) = pd(32,44) - rrt(129) * density(32) 
  pd(44,32) = pd(44,32) - rrt(129) * density(44) 
  pd(44,44) = pd(44,44) - rrt(129) * density(32) 
  pd(03,32) = pd(03,32) + rrt(130) * density(45) 
  pd(03,45) = pd(03,45) + rrt(130) * density(32) 
  pd(31,32) = pd(31,32) + rrt(130) * density(45) 
  pd(31,45) = pd(31,45) + rrt(130) * density(32) 
  pd(32,32) = pd(32,32) - rrt(130) * density(45) 
  pd(32,45) = pd(32,45) - rrt(130) * density(32) 
  pd(45,32) = pd(45,32) - rrt(130) * density(45) 
  pd(45,45) = pd(45,45) - rrt(130) * density(32) 
  pd(29,32) = pd(29,32) + rrt(131) * density(45) * 2.0d0
  pd(29,45) = pd(29,45) + rrt(131) * density(32) * 2.0d0
  pd(31,32) = pd(31,32) + rrt(131) * density(45) 
  pd(31,45) = pd(31,45) + rrt(131) * density(32) 
  pd(32,32) = pd(32,32) - rrt(131) * density(45) 
  pd(32,45) = pd(32,45) - rrt(131) * density(32) 
  pd(45,32) = pd(45,32) - rrt(131) * density(45) 
  pd(45,45) = pd(45,45) - rrt(131) * density(32) 
  pd(01,32) = pd(01,32) + rrt(132) * density(45) 
  pd(01,45) = pd(01,45) + rrt(132) * density(32) 
  pd(29,32) = pd(29,32) + rrt(132) * density(45) 
  pd(29,45) = pd(29,45) + rrt(132) * density(32) 
  pd(32,32) = pd(32,32) - rrt(132) * density(45) 
  pd(32,45) = pd(32,45) - rrt(132) * density(32) 
  pd(45,32) = pd(45,32) - rrt(132) * density(45) 
  pd(45,45) = pd(45,45) - rrt(132) * density(32) 
  pd(28,32) = pd(28,32) + rrt(133) * density(42) 
  pd(28,42) = pd(28,42) + rrt(133) * density(32) 
  pd(30,32) = pd(30,32) + rrt(133) * density(42) 
  pd(30,42) = pd(30,42) + rrt(133) * density(32) 
  pd(32,32) = pd(32,32) - rrt(133) * density(42) 
  pd(32,42) = pd(32,42) - rrt(133) * density(32) 
  pd(42,32) = pd(42,32) - rrt(133) * density(42) 
  pd(42,42) = pd(42,42) - rrt(133) * density(32) 
  pd(29,32) = pd(29,32) + rrt(134) * density(32) * density(38) * 2.0d0
  pd(29,38) = pd(29,38) + rrt(134) * density(32)**2 
  pd(32,32) = pd(32,32) - rrt(134) * density(32) * density(38) * 2.0d0
  pd(32,38) = pd(32,38) - rrt(134) * density(32)**2 
  pd(38,32) = pd(38,32) - rrt(134) * density(32) * density(38) * 2.0d0
  pd(38,38) = pd(38,38) - rrt(134) * density(32)**2 
  pd(28,32) = pd(28,32) + rrt(135) * density(32) * density(34) * 2.0d0
  pd(28,34) = pd(28,34) + rrt(135) * density(32)**2 
  pd(32,32) = pd(32,32) - rrt(135) * density(32) * density(34) * 2.0d0
  pd(32,34) = pd(32,34) - rrt(135) * density(32)**2 
  pd(34,32) = pd(34,32) - rrt(135) * density(32) * density(34) * 2.0d0
  pd(34,34) = pd(34,34) - rrt(135) * density(32)**2 
  pd(02,32) = pd(02,32) + rrt(136) * density(32) * density(35) * 2.0d0
  pd(02,35) = pd(02,35) + rrt(136) * density(32)**2 
  pd(32,32) = pd(32,32) - rrt(136) * density(32) * density(35) * 2.0d0
  pd(32,35) = pd(32,35) - rrt(136) * density(32)**2 
  pd(35,32) = pd(35,32) - rrt(136) * density(32) * density(35) * 2.0d0
  pd(35,35) = pd(35,35) - rrt(136) * density(32)**2 
  pd(03,32) = pd(03,32) + rrt(137) * density(32) * density(39) * 2.0d0
  pd(03,39) = pd(03,39) + rrt(137) * density(32)**2 
  pd(32,32) = pd(32,32) - rrt(137) * density(32) * density(39) * 2.0d0
  pd(32,39) = pd(32,39) - rrt(137) * density(32)**2 
  pd(39,32) = pd(39,32) - rrt(137) * density(32) * density(39) * 2.0d0
  pd(39,39) = pd(39,39) - rrt(137) * density(32)**2 
  pd(23,32) = pd(23,32) + rrt(138) * density(36) 
  pd(23,36) = pd(23,36) + rrt(138) * density(32) 
  pd(28,32) = pd(28,32) + rrt(138) * density(36) 
  pd(28,36) = pd(28,36) + rrt(138) * density(32) 
  pd(32,32) = pd(32,32) - rrt(138) * density(36) 
  pd(32,36) = pd(32,36) - rrt(138) * density(32) 
  pd(36,32) = pd(36,32) - rrt(138) * density(36) 
  pd(36,36) = pd(36,36) - rrt(138) * density(32) 
  pd(22,32) = pd(22,32) + rrt(139) * density(36) 
  pd(22,36) = pd(22,36) + rrt(139) * density(32) 
  pd(28,32) = pd(28,32) + rrt(139) * density(36) 
  pd(28,36) = pd(28,36) + rrt(139) * density(32) 
  pd(32,32) = pd(32,32) - rrt(139) * density(36) 
  pd(32,36) = pd(32,36) - rrt(139) * density(32) 
  pd(36,32) = pd(36,32) - rrt(139) * density(36) 
  pd(36,36) = pd(36,36) - rrt(139) * density(32) 
  pd(28,02) = pd(28,02) + rrt(140) * density(32) * density(34) 
  pd(28,32) = pd(28,32) + rrt(140) * density(02) * density(34) 
  pd(28,34) = pd(28,34) + rrt(140) * density(02) * density(32) 
  pd(32,02) = pd(32,02) - rrt(140) * density(32) * density(34) 
  pd(32,32) = pd(32,32) - rrt(140) * density(02) * density(34) 
  pd(32,34) = pd(32,34) - rrt(140) * density(02) * density(32) 
  pd(34,02) = pd(34,02) - rrt(140) * density(32) * density(34) 
  pd(34,32) = pd(34,32) - rrt(140) * density(02) * density(34) 
  pd(34,34) = pd(34,34) - rrt(140) * density(02) * density(32) 
  pd(23,02) = pd(23,02) + rrt(141) * density(32) * density(35) 
  pd(23,32) = pd(23,32) + rrt(141) * density(02) * density(35) 
  pd(23,35) = pd(23,35) + rrt(141) * density(02) * density(32) 
  pd(32,02) = pd(32,02) - rrt(141) * density(32) * density(35) 
  pd(32,32) = pd(32,32) - rrt(141) * density(02) * density(35) 
  pd(32,35) = pd(32,35) - rrt(141) * density(02) * density(32) 
  pd(35,02) = pd(35,02) - rrt(141) * density(32) * density(35) 
  pd(35,32) = pd(35,32) - rrt(141) * density(02) * density(35) 
  pd(35,35) = pd(35,35) - rrt(141) * density(02) * density(32) 
  pd(28,32) = pd(28,32) + rrt(142) * density(41) 
  pd(28,41) = pd(28,41) + rrt(142) * density(32) 
  pd(29,32) = pd(29,32) + rrt(142) * density(41) 
  pd(29,41) = pd(29,41) + rrt(142) * density(32) 
  pd(32,32) = pd(32,32) - rrt(142) * density(41) 
  pd(32,41) = pd(32,41) - rrt(142) * density(32) 
  pd(41,32) = pd(41,32) - rrt(142) * density(41) 
  pd(41,41) = pd(41,41) - rrt(142) * density(32) 
  pd(29,32) = pd(29,32) + rrt(143) * density(43) 
  pd(29,43) = pd(29,43) + rrt(143) * density(32) 
  pd(30,32) = pd(30,32) + rrt(143) * density(43) 
  pd(30,43) = pd(30,43) + rrt(143) * density(32) 
  pd(32,32) = pd(32,32) - rrt(143) * density(43) 
  pd(32,43) = pd(32,43) - rrt(143) * density(32) 
  pd(43,32) = pd(43,32) - rrt(143) * density(43) 
  pd(43,43) = pd(43,43) - rrt(143) * density(32) 
  pd(28,32) = pd(28,32) + rrt(144) * density(43) 
  pd(28,43) = pd(28,43) + rrt(144) * density(32) 
  pd(29,32) = pd(29,32) + rrt(144) * density(43) * 2.0d0
  pd(29,43) = pd(29,43) + rrt(144) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(144) * density(43) 
  pd(32,43) = pd(32,43) - rrt(144) * density(32) 
  pd(43,32) = pd(43,32) - rrt(144) * density(43) 
  pd(43,43) = pd(43,43) - rrt(144) * density(32) 
  pd(29,32) = pd(29,32) + rrt(145) * density(44) * 2.0d0
  pd(29,44) = pd(29,44) + rrt(145) * density(32) * 2.0d0
  pd(30,32) = pd(30,32) + rrt(145) * density(44) 
  pd(30,44) = pd(30,44) + rrt(145) * density(32) 
  pd(32,32) = pd(32,32) - rrt(145) * density(44) 
  pd(32,44) = pd(32,44) - rrt(145) * density(32) 
  pd(44,32) = pd(44,32) - rrt(145) * density(44) 
  pd(44,44) = pd(44,44) - rrt(145) * density(32) 
  pd(29,32) = pd(29,32) + rrt(146) * density(44) 
  pd(29,44) = pd(29,44) + rrt(146) * density(32) 
  pd(31,32) = pd(31,32) + rrt(146) * density(44) 
  pd(31,44) = pd(31,44) + rrt(146) * density(32) 
  pd(32,32) = pd(32,32) - rrt(146) * density(44) 
  pd(32,44) = pd(32,44) - rrt(146) * density(32) 
  pd(44,32) = pd(44,32) - rrt(146) * density(44) 
  pd(44,44) = pd(44,44) - rrt(146) * density(32) 
  pd(01,32) = pd(01,32) + rrt(147) * density(45) 
  pd(01,45) = pd(01,45) + rrt(147) * density(32) 
  pd(29,32) = pd(29,32) + rrt(147) * density(45) 
  pd(29,45) = pd(29,45) + rrt(147) * density(32) 
  pd(32,32) = pd(32,32) - rrt(147) * density(45) 
  pd(32,45) = pd(32,45) - rrt(147) * density(32) 
  pd(45,32) = pd(45,32) - rrt(147) * density(45) 
  pd(45,45) = pd(45,45) - rrt(147) * density(32) 
  pd(29,32) = pd(29,32) + rrt(148) * density(45) * 2.0d0
  pd(29,45) = pd(29,45) + rrt(148) * density(32) * 2.0d0
  pd(31,32) = pd(31,32) + rrt(148) * density(45) 
  pd(31,45) = pd(31,45) + rrt(148) * density(32) 
  pd(32,32) = pd(32,32) - rrt(148) * density(45) 
  pd(32,45) = pd(32,45) - rrt(148) * density(32) 
  pd(45,32) = pd(45,32) - rrt(148) * density(45) 
  pd(45,45) = pd(45,45) - rrt(148) * density(32) 
  pd(02,32) = pd(02,32) + rrt(149) * density(42) 
  pd(02,42) = pd(02,42) + rrt(149) * density(32) 
  pd(29,32) = pd(29,32) + rrt(149) * density(42) 
  pd(29,42) = pd(29,42) + rrt(149) * density(32) 
  pd(32,32) = pd(32,32) - rrt(149) * density(42) 
  pd(32,42) = pd(32,42) - rrt(149) * density(32) 
  pd(42,32) = pd(42,32) - rrt(149) * density(42) 
  pd(42,42) = pd(42,42) - rrt(149) * density(32) 
  pd(02,28) = pd(02,28) + rrt(150) * density(30) 
  pd(02,30) = pd(02,30) + rrt(150) * density(28) 
  pd(28,28) = pd(28,28) - rrt(150) * density(30) 
  pd(28,30) = pd(28,30) - rrt(150) * density(28) 
  pd(29,28) = pd(29,28) + rrt(150) * density(30) 
  pd(29,30) = pd(29,30) + rrt(150) * density(28) 
  pd(30,28) = pd(30,28) - rrt(150) * density(30) 
  pd(30,30) = pd(30,30) - rrt(150) * density(28) 
  pd(03,29) = pd(03,29) + rrt(151) * density(30) 
  pd(03,30) = pd(03,30) + rrt(151) * density(29) 
  pd(28,29) = pd(28,29) + rrt(151) * density(30) 
  pd(28,30) = pd(28,30) + rrt(151) * density(29) 
  pd(29,29) = pd(29,29) - rrt(151) * density(30) 
  pd(29,30) = pd(29,30) - rrt(151) * density(29) 
  pd(30,29) = pd(30,29) - rrt(151) * density(30) 
  pd(30,30) = pd(30,30) - rrt(151) * density(29) 
  pd(02,30) = pd(02,30) + rrt(152) * density(30) * 2.0d0
  pd(03,30) = pd(03,30) + rrt(152) * density(30) * 2.0d0
  pd(30,30) = pd(30,30) - rrt(152) * density(30) * 4.0d0
  pd(28,30) = pd(28,30) + rrt(153) * density(30) * 2.0d0
  pd(30,30) = pd(30,30) - rrt(153) * density(30) * 4.0d0
  pd(31,30) = pd(31,30) + rrt(153) * density(30) * 2.0d0
  pd(02,30) = pd(02,30) + rrt(154) * density(30) * 2.0d0
  pd(29,30) = pd(29,30) + rrt(154) * density(30) * 4.0d0
  pd(30,30) = pd(30,30) - rrt(154) * density(30) * 4.0d0
  pd(03,29) = pd(03,29) + rrt(155) * density(31) 
  pd(03,31) = pd(03,31) + rrt(155) * density(29) 
  pd(29,29) = pd(29,29) - rrt(155) * density(31) 
  pd(29,31) = pd(29,31) - rrt(155) * density(29) 
  pd(30,29) = pd(30,29) + rrt(155) * density(31) 
  pd(30,31) = pd(30,31) + rrt(155) * density(29) 
  pd(31,29) = pd(31,29) - rrt(155) * density(31) 
  pd(31,31) = pd(31,31) - rrt(155) * density(29) 
  pd(02,28) = pd(02,28) + rrt(156) * density(31) 
  pd(02,31) = pd(02,31) + rrt(156) * density(28) 
  pd(28,28) = pd(28,28) - rrt(156) * density(31) 
  pd(28,31) = pd(28,31) - rrt(156) * density(28) 
  pd(29,28) = pd(29,28) + rrt(156) * density(31) * 2.0d0
  pd(29,31) = pd(29,31) + rrt(156) * density(28) * 2.0d0
  pd(31,28) = pd(31,28) - rrt(156) * density(31) 
  pd(31,31) = pd(31,31) - rrt(156) * density(28) 
  pd(02,28) = pd(02,28) + rrt(157) * density(31) 
  pd(02,31) = pd(02,31) + rrt(157) * density(28) 
  pd(03,28) = pd(03,28) + rrt(157) * density(31) 
  pd(03,31) = pd(03,31) + rrt(157) * density(28) 
  pd(28,28) = pd(28,28) - rrt(157) * density(31) 
  pd(28,31) = pd(28,31) - rrt(157) * density(28) 
  pd(31,28) = pd(31,28) - rrt(157) * density(31) 
  pd(31,31) = pd(31,31) - rrt(157) * density(28) 
  pd(01,30) = pd(01,30) + rrt(158) * density(31) 
  pd(01,31) = pd(01,31) + rrt(158) * density(30) 
  pd(28,30) = pd(28,30) + rrt(158) * density(31) 
  pd(28,31) = pd(28,31) + rrt(158) * density(30) 
  pd(30,30) = pd(30,30) - rrt(158) * density(31) 
  pd(30,31) = pd(30,31) - rrt(158) * density(30) 
  pd(31,30) = pd(31,30) - rrt(158) * density(31) 
  pd(31,31) = pd(31,31) - rrt(158) * density(30) 
  pd(01,03) = pd(01,03) + rrt(159) * density(31) 
  pd(01,31) = pd(01,31) + rrt(159) * density(03) 
  pd(03,03) = pd(03,03) - rrt(159) * density(31) 
  pd(03,31) = pd(03,31) - rrt(159) * density(03) 
  pd(29,03) = pd(29,03) + rrt(159) * density(31) 
  pd(29,31) = pd(29,31) + rrt(159) * density(03) 
  pd(31,03) = pd(31,03) - rrt(159) * density(31) 
  pd(31,31) = pd(31,31) - rrt(159) * density(03) 
  pd(01,01) = pd(01,01) - rrt(160) * density(29) 
  pd(01,29) = pd(01,29) - rrt(160) * density(01) 
  pd(03,01) = pd(03,01) + rrt(160) * density(29) 
  pd(03,29) = pd(03,29) + rrt(160) * density(01) 
  pd(29,01) = pd(29,01) - rrt(160) * density(29) 
  pd(29,29) = pd(29,29) - rrt(160) * density(01) 
  pd(31,01) = pd(31,01) + rrt(160) * density(29) 
  pd(31,29) = pd(31,29) + rrt(160) * density(01) 
  pd(01,31) = pd(01,31) + rrt(161) * density(31) * 2.0d0
  pd(30,31) = pd(30,31) + rrt(161) * density(31) * 2.0d0
  pd(31,31) = pd(31,31) - rrt(161) * density(31) * 4.0d0
  pd(01,01) = pd(01,01) - rrt(162) 
  pd(29,01) = pd(29,01) + rrt(162) 
  pd(31,01) = pd(31,01) + rrt(162) 
  pd(01,01) = pd(01,01) - rrt(163) 
  pd(03,01) = pd(03,01) + rrt(163) 
  pd(30,01) = pd(30,01) + rrt(163) 
  pd(03,03) = pd(03,03) - rrt(164) * density(28) 
  pd(03,28) = pd(03,28) - rrt(164) * density(03) 
  pd(28,03) = pd(28,03) - rrt(164) * density(28) 
  pd(28,28) = pd(28,28) - rrt(164) * density(03) 
  pd(29,03) = pd(29,03) + rrt(164) * density(28) 
  pd(29,28) = pd(29,28) + rrt(164) * density(03) 
  pd(30,03) = pd(30,03) + rrt(164) * density(28) 
  pd(30,28) = pd(30,28) + rrt(164) * density(03) 
  pd(02,02) = pd(02,02) - rrt(165) * density(29) 
  pd(02,29) = pd(02,29) - rrt(165) * density(02) 
  pd(28,02) = pd(28,02) + rrt(165) * density(29) 
  pd(28,29) = pd(28,29) + rrt(165) * density(02) 
  pd(29,02) = pd(29,02) - rrt(165) * density(29) 
  pd(29,29) = pd(29,29) - rrt(165) * density(02) 
  pd(30,02) = pd(30,02) + rrt(165) * density(29) 
  pd(30,29) = pd(30,29) + rrt(165) * density(02) 
  pd(03,03) = pd(03,03) - rrt(166) * density(30) 
  pd(03,30) = pd(03,30) - rrt(166) * density(03) 
  pd(29,03) = pd(29,03) + rrt(166) * density(30) 
  pd(29,30) = pd(29,30) + rrt(166) * density(03) 
  pd(30,03) = pd(30,03) - rrt(166) * density(30) 
  pd(30,30) = pd(30,30) - rrt(166) * density(03) 
  pd(31,03) = pd(31,03) + rrt(166) * density(30) 
  pd(31,30) = pd(31,30) + rrt(166) * density(03) 
  pd(01,01) = pd(01,01) - rrt(167) * density(30) 
  pd(01,30) = pd(01,30) - rrt(167) * density(01) 
  pd(30,01) = pd(30,01) - rrt(167) * density(30) 
  pd(30,30) = pd(30,30) - rrt(167) * density(01) 
  pd(31,01) = pd(31,01) + rrt(167) * density(30) * 2.0d0
  pd(31,30) = pd(31,30) + rrt(167) * density(01) * 2.0d0
  pd(28,28) = pd(28,28) - rrt(168) * density(31) 
  pd(28,31) = pd(28,31) - rrt(168) * density(28) 
  pd(30,28) = pd(30,28) + rrt(168) * density(31) * 2.0d0
  pd(30,31) = pd(30,31) + rrt(168) * density(28) * 2.0d0
  pd(31,28) = pd(31,28) - rrt(168) * density(31) 
  pd(31,31) = pd(31,31) - rrt(168) * density(28) 
  pd(01,01) = pd(01,01) - rrt(169) * density(10) 
  pd(01,10) = pd(01,10) - rrt(169) * density(01) 
  pd(02,01) = pd(02,01) + rrt(169) * density(10) 
  pd(02,10) = pd(02,10) + rrt(169) * density(01) 
  pd(04,01) = pd(04,01) + rrt(169) * density(10) 
  pd(04,10) = pd(04,10) + rrt(169) * density(01) 
  pd(10,01) = pd(10,01) - rrt(169) * density(10) 
  pd(10,10) = pd(10,10) - rrt(169) * density(01) 
  pd(01,01) = pd(01,01) - rrt(170) * density(11) 
  pd(01,11) = pd(01,11) - rrt(170) * density(01) 
  pd(02,01) = pd(02,01) + rrt(170) * density(11) 
  pd(02,11) = pd(02,11) + rrt(170) * density(01) 
  pd(04,01) = pd(04,01) + rrt(170) * density(11) 
  pd(04,11) = pd(04,11) + rrt(170) * density(01) 
  pd(11,01) = pd(11,01) - rrt(170) * density(11) 
  pd(11,11) = pd(11,11) - rrt(170) * density(01) 
  pd(01,01) = pd(01,01) - rrt(171) * density(12) 
  pd(01,12) = pd(01,12) - rrt(171) * density(01) 
  pd(02,01) = pd(02,01) + rrt(171) * density(12) 
  pd(02,12) = pd(02,12) + rrt(171) * density(01) 
  pd(04,01) = pd(04,01) + rrt(171) * density(12) 
  pd(04,12) = pd(04,12) + rrt(171) * density(01) 
  pd(12,01) = pd(12,01) - rrt(171) * density(12) 
  pd(12,12) = pd(12,12) - rrt(171) * density(01) 
  pd(01,01) = pd(01,01) - rrt(172) * density(13) 
  pd(01,13) = pd(01,13) - rrt(172) * density(01) 
  pd(02,01) = pd(02,01) + rrt(172) * density(13) 
  pd(02,13) = pd(02,13) + rrt(172) * density(01) 
  pd(04,01) = pd(04,01) + rrt(172) * density(13) 
  pd(04,13) = pd(04,13) + rrt(172) * density(01) 
  pd(13,01) = pd(13,01) - rrt(172) * density(13) 
  pd(13,13) = pd(13,13) - rrt(172) * density(01) 
  pd(01,01) = pd(01,01) - rrt(173) * density(14) 
  pd(01,14) = pd(01,14) - rrt(173) * density(01) 
  pd(02,01) = pd(02,01) + rrt(173) * density(14) 
  pd(02,14) = pd(02,14) + rrt(173) * density(01) 
  pd(04,01) = pd(04,01) + rrt(173) * density(14) 
  pd(04,14) = pd(04,14) + rrt(173) * density(01) 
  pd(14,01) = pd(14,01) - rrt(173) * density(14) 
  pd(14,14) = pd(14,14) - rrt(173) * density(01) 
  pd(01,01) = pd(01,01) - rrt(174) * density(15) 
  pd(01,15) = pd(01,15) - rrt(174) * density(01) 
  pd(02,01) = pd(02,01) + rrt(174) * density(15) 
  pd(02,15) = pd(02,15) + rrt(174) * density(01) 
  pd(04,01) = pd(04,01) + rrt(174) * density(15) 
  pd(04,15) = pd(04,15) + rrt(174) * density(01) 
  pd(15,01) = pd(15,01) - rrt(174) * density(15) 
  pd(15,15) = pd(15,15) - rrt(174) * density(01) 
  pd(01,01) = pd(01,01) - rrt(175) * density(16) 
  pd(01,16) = pd(01,16) - rrt(175) * density(01) 
  pd(02,01) = pd(02,01) + rrt(175) * density(16) 
  pd(02,16) = pd(02,16) + rrt(175) * density(01) 
  pd(04,01) = pd(04,01) + rrt(175) * density(16) 
  pd(04,16) = pd(04,16) + rrt(175) * density(01) 
  pd(16,01) = pd(16,01) - rrt(175) * density(16) 
  pd(16,16) = pd(16,16) - rrt(175) * density(01) 
  pd(01,01) = pd(01,01) - rrt(176) * density(17) 
  pd(01,17) = pd(01,17) - rrt(176) * density(01) 
  pd(02,01) = pd(02,01) + rrt(176) * density(17) 
  pd(02,17) = pd(02,17) + rrt(176) * density(01) 
  pd(04,01) = pd(04,01) + rrt(176) * density(17) 
  pd(04,17) = pd(04,17) + rrt(176) * density(01) 
  pd(17,01) = pd(17,01) - rrt(176) * density(17) 
  pd(17,17) = pd(17,17) - rrt(176) * density(01) 
  pd(01,01) = pd(01,01) - rrt(177) * density(39) 
  pd(01,39) = pd(01,39) - rrt(177) * density(01) 
  pd(03,01) = pd(03,01) + rrt(177) * density(39) 
  pd(03,39) = pd(03,39) + rrt(177) * density(01) 
  pd(39,01) = pd(39,01) - rrt(177) * density(39) 
  pd(39,39) = pd(39,39) - rrt(177) * density(01) 
  pd(44,01) = pd(44,01) + rrt(177) * density(39) 
  pd(44,39) = pd(44,39) + rrt(177) * density(01) 
  pd(03,29) = pd(03,29) + rrt(178) * density(39) 
  pd(03,39) = pd(03,39) + rrt(178) * density(29) 
  pd(29,29) = pd(29,29) - rrt(178) * density(39) 
  pd(29,39) = pd(29,39) - rrt(178) * density(29) 
  pd(38,29) = pd(38,29) + rrt(178) * density(39) 
  pd(38,39) = pd(38,39) + rrt(178) * density(29) 
  pd(39,29) = pd(39,29) - rrt(178) * density(39) 
  pd(39,39) = pd(39,39) - rrt(178) * density(29) 
  pd(01,01) = pd(01,01) - rrt(179) * density(22) 
  pd(01,22) = pd(01,22) - rrt(179) * density(01) 
  pd(02,01) = pd(02,01) + rrt(179) * density(22) 
  pd(02,22) = pd(02,22) + rrt(179) * density(01) 
  pd(22,01) = pd(22,01) - rrt(179) * density(22) 
  pd(22,22) = pd(22,22) - rrt(179) * density(01) 
  pd(29,01) = pd(29,01) + rrt(179) * density(22) 
  pd(29,22) = pd(29,22) + rrt(179) * density(01) 
  pd(31,01) = pd(31,01) + rrt(179) * density(22) 
  pd(31,22) = pd(31,22) + rrt(179) * density(01) 
  pd(23,02) = pd(23,02) + rrt(180) * density(24) 
  pd(23,24) = pd(23,24) + rrt(180) * density(02) 
  pd(24,02) = pd(24,02) - rrt(180) * density(24) 
  pd(24,24) = pd(24,24) - rrt(180) * density(02) 
  pd(24,02) = pd(24,02) - rrt(181) * density(24) 
  pd(24,24) = pd(24,24) - rrt(181) * density(02) 
  pd(25,02) = pd(25,02) + rrt(181) * density(24) 
  pd(25,24) = pd(25,24) + rrt(181) * density(02) 
  pd(22,03) = pd(22,03) + rrt(182) * density(23) 
  pd(22,23) = pd(22,23) + rrt(182) * density(03) 
  pd(23,03) = pd(23,03) - rrt(182) * density(23) 
  pd(23,23) = pd(23,23) - rrt(182) * density(03) 
  pd(22,02) = pd(22,02) + rrt(183) * density(23) 
  pd(22,23) = pd(22,23) + rrt(183) * density(02) 
  pd(23,02) = pd(23,02) - rrt(183) * density(23) 
  pd(23,23) = pd(23,23) - rrt(183) * density(02) 
  pd(22,23) = pd(22,23) + rrt(184) * density(28) 
  pd(22,28) = pd(22,28) + rrt(184) * density(23) 
  pd(23,23) = pd(23,23) - rrt(184) * density(28) 
  pd(23,28) = pd(23,28) - rrt(184) * density(23) 
  pd(02,02) = pd(02,02) - rrt(185) * density(23) 
  pd(02,23) = pd(02,23) - rrt(185) * density(02) 
  pd(15,02) = pd(15,02) + rrt(185) * density(23) 
  pd(15,23) = pd(15,23) + rrt(185) * density(02) 
  pd(22,02) = pd(22,02) + rrt(185) * density(23) 
  pd(22,23) = pd(22,23) + rrt(185) * density(02) 
  pd(23,02) = pd(23,02) - rrt(185) * density(23) 
  pd(23,23) = pd(23,23) - rrt(185) * density(02) 
  pd(10,10) = pd(10,10) - rrt(186) * density(23) 
  pd(10,23) = pd(10,23) - rrt(186) * density(10) 
  pd(16,10) = pd(16,10) + rrt(186) * density(23) 
  pd(16,23) = pd(16,23) + rrt(186) * density(10) 
  pd(22,10) = pd(22,10) + rrt(186) * density(23) 
  pd(22,23) = pd(22,23) + rrt(186) * density(10) 
  pd(23,10) = pd(23,10) - rrt(186) * density(23) 
  pd(23,23) = pd(23,23) - rrt(186) * density(10) 
  pd(11,11) = pd(11,11) - rrt(187) * density(23) 
  pd(11,23) = pd(11,23) - rrt(187) * density(11) 
  pd(17,11) = pd(17,11) + rrt(187) * density(23) 
  pd(17,23) = pd(17,23) + rrt(187) * density(11) 
  pd(22,11) = pd(22,11) + rrt(187) * density(23) 
  pd(22,23) = pd(22,23) + rrt(187) * density(11) 
  pd(23,11) = pd(23,11) - rrt(187) * density(23) 
  pd(23,23) = pd(23,23) - rrt(187) * density(11) 
  pd(02,02) = pd(02,02) - rrt(188) * density(25) 
  pd(02,25) = pd(02,25) - rrt(188) * density(02) 
  pd(22,02) = pd(22,02) + rrt(188) * density(25) 
  pd(22,25) = pd(22,25) + rrt(188) * density(02) 
  pd(23,02) = pd(23,02) + rrt(188) * density(25) 
  pd(23,25) = pd(23,25) + rrt(188) * density(02) 
  pd(25,02) = pd(25,02) - rrt(188) * density(25) 
  pd(25,25) = pd(25,25) - rrt(188) * density(02) 
  pd(26,02) = pd(26,02) - rrt(189) * density(26) 
  pd(26,26) = pd(26,26) - rrt(189) * density(02) 
  pd(28,02) = pd(28,02) + rrt(189) * density(26) 
  pd(28,26) = pd(28,26) + rrt(189) * density(02) 
  pd(03,03) = pd(03,03) - rrt(190) * density(26) 
  pd(03,26) = pd(03,26) - rrt(190) * density(03) 
  pd(26,03) = pd(26,03) - rrt(190) * density(26) 
  pd(26,26) = pd(26,26) - rrt(190) * density(03) 
  pd(29,03) = pd(29,03) + rrt(190) * density(26) 
  pd(29,26) = pd(29,26) + rrt(190) * density(03) 
  pd(30,03) = pd(30,03) + rrt(190) * density(26) 
  pd(30,26) = pd(30,26) + rrt(190) * density(03) 
  pd(01,01) = pd(01,01) - rrt(191) * density(26) 
  pd(01,26) = pd(01,26) - rrt(191) * density(01) 
  pd(26,01) = pd(26,01) - rrt(191) * density(26) 
  pd(26,26) = pd(26,26) - rrt(191) * density(01) 
  pd(30,01) = pd(30,01) + rrt(191) * density(26) 
  pd(30,26) = pd(30,26) + rrt(191) * density(01) 
  pd(31,01) = pd(31,01) + rrt(191) * density(26) 
  pd(31,26) = pd(31,26) + rrt(191) * density(01) 
  pd(27,02) = pd(27,02) - rrt(192) * density(27) 
  pd(27,27) = pd(27,27) - rrt(192) * density(02) 
  pd(28,02) = pd(28,02) + rrt(192) * density(27) 
  pd(28,27) = pd(28,27) + rrt(192) * density(02) 
  pd(26,27) = pd(26,27) + rrt(193) * density(28) 
  pd(26,28) = pd(26,28) + rrt(193) * density(27) 
  pd(27,27) = pd(27,27) - rrt(193) * density(28) 
  pd(27,28) = pd(27,28) - rrt(193) * density(27) 
  pd(03,03) = pd(03,03) - rrt(194) * density(27) 
  pd(03,27) = pd(03,27) - rrt(194) * density(03) 
  pd(27,03) = pd(27,03) - rrt(194) * density(27) 
  pd(27,27) = pd(27,27) - rrt(194) * density(03) 
  pd(29,03) = pd(29,03) + rrt(194) * density(27) 
  pd(29,27) = pd(29,27) + rrt(194) * density(03) 
  pd(30,03) = pd(30,03) + rrt(194) * density(27) 
  pd(30,27) = pd(30,27) + rrt(194) * density(03) 
  pd(26,27) = pd(26,27) + rrt(195) 
  pd(27,27) = pd(27,27) - rrt(195) 
  pd(26,26) = pd(26,26) - rrt(196) 
  pd(28,26) = pd(28,26) + rrt(196) 
  pd(27,27) = pd(27,27) - rrt(197) 
  pd(28,27) = pd(28,27) + rrt(197) 
  pd(29,33) = pd(29,33) + rrt(198) * density(39) * 3.0d0
  pd(29,39) = pd(29,39) + rrt(198) * density(33) * 3.0d0
  pd(33,33) = pd(33,33) - rrt(198) * density(39) 
  pd(33,39) = pd(33,39) - rrt(198) * density(33) 
  pd(39,33) = pd(39,33) - rrt(198) * density(39) 
  pd(39,39) = pd(39,39) - rrt(198) * density(33) 
  pd(03,33) = pd(03,33) + rrt(199) * density(40) 
  pd(03,40) = pd(03,40) + rrt(199) * density(33) 
  pd(29,33) = pd(29,33) + rrt(199) * density(40) * 2.0d0
  pd(29,40) = pd(29,40) + rrt(199) * density(33) * 2.0d0
  pd(33,33) = pd(33,33) - rrt(199) * density(40) 
  pd(33,40) = pd(33,40) - rrt(199) * density(33) 
  pd(40,33) = pd(40,33) - rrt(199) * density(40) 
  pd(40,40) = pd(40,40) - rrt(199) * density(33) 
  pd(02,33) = pd(02,33) + rrt(200) * density(35) 
  pd(02,35) = pd(02,35) + rrt(200) * density(33) 
  pd(29,33) = pd(29,33) + rrt(200) * density(35) 
  pd(29,35) = pd(29,35) + rrt(200) * density(33) 
  pd(33,33) = pd(33,33) - rrt(200) * density(35) 
  pd(33,35) = pd(33,35) - rrt(200) * density(33) 
  pd(35,33) = pd(35,33) - rrt(200) * density(35) 
  pd(35,35) = pd(35,35) - rrt(200) * density(33) 
  pd(02,33) = pd(02,33) + rrt(201) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(201) * density(33) * 2.0d0
  pd(29,33) = pd(29,33) + rrt(201) * density(37) 
  pd(29,37) = pd(29,37) + rrt(201) * density(33) 
  pd(33,33) = pd(33,33) - rrt(201) * density(37) 
  pd(33,37) = pd(33,37) - rrt(201) * density(33) 
  pd(37,33) = pd(37,33) - rrt(201) * density(37) 
  pd(37,37) = pd(37,37) - rrt(201) * density(33) 
  pd(02,33) = pd(02,33) + rrt(202) * density(42) 
  pd(02,42) = pd(02,42) + rrt(202) * density(33) 
  pd(03,33) = pd(03,33) + rrt(202) * density(42) 
  pd(03,42) = pd(03,42) + rrt(202) * density(33) 
  pd(33,33) = pd(33,33) - rrt(202) * density(42) 
  pd(33,42) = pd(33,42) - rrt(202) * density(33) 
  pd(42,33) = pd(42,33) - rrt(202) * density(42) 
  pd(42,42) = pd(42,42) - rrt(202) * density(33) 
  pd(01,01) = pd(01,01) - rrt(203) * density(35) 
  pd(01,35) = pd(01,35) - rrt(203) * density(01) 
  pd(02,01) = pd(02,01) + rrt(203) * density(35) 
  pd(02,35) = pd(02,35) + rrt(203) * density(01) 
  pd(35,01) = pd(35,01) - rrt(203) * density(35) 
  pd(35,35) = pd(35,35) - rrt(203) * density(01) 
  pd(44,01) = pd(44,01) + rrt(203) * density(35) 
  pd(44,35) = pd(44,35) + rrt(203) * density(01) 
  pd(03,03) = pd(03,03) - rrt(204) * density(39) 
  pd(03,39) = pd(03,39) - rrt(204) * density(03) 
  pd(29,03) = pd(29,03) + rrt(204) * density(39) 
  pd(29,39) = pd(29,39) + rrt(204) * density(03) 
  pd(39,03) = pd(39,03) - rrt(204) * density(39) 
  pd(39,39) = pd(39,39) - rrt(204) * density(03) 
  pd(40,03) = pd(40,03) + rrt(204) * density(39) 
  pd(40,39) = pd(40,39) + rrt(204) * density(03) 
  pd(01,01) = pd(01,01) - rrt(205) * density(34) 
  pd(01,34) = pd(01,34) - rrt(205) * density(01) 
  pd(03,01) = pd(03,01) + rrt(205) * density(34) 
  pd(03,34) = pd(03,34) + rrt(205) * density(01) 
  pd(34,01) = pd(34,01) - rrt(205) * density(34) 
  pd(34,34) = pd(34,34) - rrt(205) * density(01) 
  pd(42,01) = pd(42,01) + rrt(205) * density(34) 
  pd(42,34) = pd(42,34) + rrt(205) * density(01) 
  pd(03,03) = pd(03,03) - rrt(206) * density(35) 
  pd(03,35) = pd(03,35) - rrt(206) * density(03) 
  pd(29,03) = pd(29,03) + rrt(206) * density(35) 
  pd(29,35) = pd(29,35) + rrt(206) * density(03) 
  pd(35,03) = pd(35,03) - rrt(206) * density(35) 
  pd(35,35) = pd(35,35) - rrt(206) * density(03) 
  pd(42,03) = pd(42,03) + rrt(206) * density(35) 
  pd(42,35) = pd(42,35) + rrt(206) * density(03) 
  pd(02,02) = pd(02,02) - rrt(207) * density(39) 
  pd(02,39) = pd(02,39) - rrt(207) * density(02) 
  pd(29,02) = pd(29,02) + rrt(207) * density(39) 
  pd(29,39) = pd(29,39) + rrt(207) * density(02) 
  pd(39,02) = pd(39,02) - rrt(207) * density(39) 
  pd(39,39) = pd(39,39) - rrt(207) * density(02) 
  pd(42,02) = pd(42,02) + rrt(207) * density(39) 
  pd(42,39) = pd(42,39) + rrt(207) * density(02) 
  pd(02,02) = pd(02,02) - rrt(208) * density(41) 
  pd(02,41) = pd(02,41) - rrt(208) * density(02) 
  pd(28,02) = pd(28,02) + rrt(208) * density(41) 
  pd(28,41) = pd(28,41) + rrt(208) * density(02) 
  pd(41,02) = pd(41,02) - rrt(208) * density(41) 
  pd(41,41) = pd(41,41) - rrt(208) * density(02) 
  pd(42,02) = pd(42,02) + rrt(208) * density(41) 
  pd(42,41) = pd(42,41) + rrt(208) * density(02) 
  pd(01,01) = pd(01,01) - rrt(209) * density(42) 
  pd(01,42) = pd(01,42) - rrt(209) * density(01) 
  pd(02,01) = pd(02,01) + rrt(209) * density(42) 
  pd(02,42) = pd(02,42) + rrt(209) * density(01) 
  pd(42,01) = pd(42,01) - rrt(209) * density(42) 
  pd(42,42) = pd(42,42) - rrt(209) * density(01) 
  pd(45,01) = pd(45,01) + rrt(209) * density(42) 
  pd(45,42) = pd(45,42) + rrt(209) * density(01) 
  pd(01,01) = pd(01,01) - rrt(210) * density(41) 
  pd(01,41) = pd(01,41) - rrt(210) * density(01) 
  pd(28,01) = pd(28,01) + rrt(210) * density(41) 
  pd(28,41) = pd(28,41) + rrt(210) * density(01) 
  pd(41,01) = pd(41,01) - rrt(210) * density(41) 
  pd(41,41) = pd(41,41) - rrt(210) * density(01) 
  pd(45,01) = pd(45,01) + rrt(210) * density(41) 
  pd(45,41) = pd(45,41) + rrt(210) * density(01) 
  pd(01,01) = pd(01,01) - rrt(211) * density(43) 
  pd(01,43) = pd(01,43) - rrt(211) * density(01) 
  pd(30,01) = pd(30,01) + rrt(211) * density(43) 
  pd(30,43) = pd(30,43) + rrt(211) * density(01) 
  pd(43,01) = pd(43,01) - rrt(211) * density(43) 
  pd(43,43) = pd(43,43) - rrt(211) * density(01) 
  pd(45,01) = pd(45,01) + rrt(211) * density(43) 
  pd(45,43) = pd(45,43) + rrt(211) * density(01) 
  pd(01,01) = pd(01,01) - rrt(212) * density(44) 
  pd(01,44) = pd(01,44) - rrt(212) * density(01) 
  pd(31,01) = pd(31,01) + rrt(212) * density(44) 
  pd(31,44) = pd(31,44) + rrt(212) * density(01) 
  pd(44,01) = pd(44,01) - rrt(212) * density(44) 
  pd(44,44) = pd(44,44) - rrt(212) * density(01) 
  pd(45,01) = pd(45,01) + rrt(212) * density(44) 
  pd(45,44) = pd(45,44) + rrt(212) * density(01) 
  pd(22,22) = pd(22,22) - rrt(213) * density(35) 
  pd(22,35) = pd(22,35) - rrt(213) * density(22) 
  pd(28,22) = pd(28,22) + rrt(213) * density(35) 
  pd(28,35) = pd(28,35) + rrt(213) * density(22) 
  pd(35,22) = pd(35,22) - rrt(213) * density(35) 
  pd(35,35) = pd(35,35) - rrt(213) * density(22) 
  pd(36,22) = pd(36,22) + rrt(213) * density(35) 
  pd(36,35) = pd(36,35) + rrt(213) * density(22) 
  pd(02,28) = pd(02,28) + rrt(214) * density(36) 
  pd(02,36) = pd(02,36) + rrt(214) * density(28) 
  pd(28,28) = pd(28,28) - rrt(214) * density(36) 
  pd(28,36) = pd(28,36) - rrt(214) * density(28) 
  pd(35,28) = pd(35,28) + rrt(214) * density(36) 
  pd(35,36) = pd(35,36) + rrt(214) * density(28) 
  pd(36,28) = pd(36,28) - rrt(214) * density(36) 
  pd(36,36) = pd(36,36) - rrt(214) * density(28) 
  pd(28,02) = pd(28,02) - rrt(215) * density(28) * density(35) 
  pd(28,28) = pd(28,28) - rrt(215) * density(02) * density(35) 
  pd(28,35) = pd(28,35) - rrt(215) * density(02) * density(28) 
  pd(35,02) = pd(35,02) - rrt(215) * density(28) * density(35) 
  pd(35,28) = pd(35,28) - rrt(215) * density(02) * density(35) 
  pd(35,35) = pd(35,35) - rrt(215) * density(02) * density(28) 
  pd(36,02) = pd(36,02) + rrt(215) * density(28) * density(35) 
  pd(36,28) = pd(36,28) + rrt(215) * density(02) * density(35) 
  pd(36,35) = pd(36,35) + rrt(215) * density(02) * density(28) 
  pd(02,02) = pd(02,02) - rrt(216) * density(02) * density(34) * 2.0d0
  pd(02,34) = pd(02,34) - rrt(216) * density(02)**2 
  pd(34,02) = pd(34,02) - rrt(216) * density(02) * density(34) * 2.0d0
  pd(34,34) = pd(34,34) - rrt(216) * density(02)**2 
  pd(36,02) = pd(36,02) + rrt(216) * density(02) * density(34) * 2.0d0
  pd(36,34) = pd(36,34) + rrt(216) * density(02)**2 
  pd(02,02) = pd(02,02) - rrt(217) * density(02) * density(35) * 2.0d0
  pd(02,35) = pd(02,35) - rrt(217) * density(02)**2 
  pd(35,02) = pd(35,02) - rrt(217) * density(02) * density(35) * 2.0d0
  pd(35,35) = pd(35,35) - rrt(217) * density(02)**2 
  pd(37,02) = pd(37,02) + rrt(217) * density(02) * density(35) * 2.0d0
  pd(37,35) = pd(37,35) + rrt(217) * density(02)**2 
  pd(02,28) = pd(02,28) + rrt(218) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(218) * density(28) * 2.0d0
  pd(28,28) = pd(28,28) - rrt(218) * density(37) 
  pd(28,37) = pd(28,37) - rrt(218) * density(28) 
  pd(34,28) = pd(34,28) + rrt(218) * density(37) 
  pd(34,37) = pd(34,37) + rrt(218) * density(28) 
  pd(37,28) = pd(37,28) - rrt(218) * density(37) 
  pd(37,37) = pd(37,37) - rrt(218) * density(28) 
  pd(02,02) = pd(02,02) + rrt(219) * density(37) 
  pd(02,37) = pd(02,37) + rrt(219) * density(02) 
  pd(35,02) = pd(35,02) + rrt(219) * density(37) 
  pd(35,37) = pd(35,37) + rrt(219) * density(02) 
  pd(37,02) = pd(37,02) - rrt(219) * density(37) 
  pd(37,37) = pd(37,37) - rrt(219) * density(02) 
  pd(28,32) = pd(28,32) + rrt(220) * density(34) 
  pd(28,34) = pd(28,34) + rrt(220) * density(32) 
  pd(32,32) = pd(32,32) - rrt(220) * density(34) 
  pd(32,34) = pd(32,34) - rrt(220) * density(32) 
  pd(34,32) = pd(34,32) - rrt(220) * density(34) 
  pd(34,34) = pd(34,34) - rrt(220) * density(32) 
  pd(02,32) = pd(02,32) + rrt(221) * density(35) 
  pd(02,35) = pd(02,35) + rrt(221) * density(32) 
  pd(32,32) = pd(32,32) - rrt(221) * density(35) 
  pd(32,35) = pd(32,35) - rrt(221) * density(32) 
  pd(35,32) = pd(35,32) - rrt(221) * density(35) 
  pd(35,35) = pd(35,35) - rrt(221) * density(32) 
  pd(02,03) = pd(02,03) + rrt(222) * density(24) 
  pd(02,24) = pd(02,24) + rrt(222) * density(03) 
  pd(03,03) = pd(03,03) - rrt(222) * density(24) 
  pd(03,24) = pd(03,24) - rrt(222) * density(03) 
  pd(24,03) = pd(24,03) - rrt(222) * density(24) 
  pd(24,24) = pd(24,24) - rrt(222) * density(03) 
  pd(29,03) = pd(29,03) + rrt(222) * density(24) * 2.0d0
  pd(29,24) = pd(29,24) + rrt(222) * density(03) * 2.0d0
  pd(02,24) = pd(02,24) + rrt(223) * density(29) 
  pd(02,29) = pd(02,29) + rrt(223) * density(24) 
  pd(24,24) = pd(24,24) - rrt(223) * density(29) 
  pd(24,29) = pd(24,29) - rrt(223) * density(24) 
  pd(02,24) = pd(02,24) + rrt(224) * density(28) 
  pd(02,28) = pd(02,28) + rrt(224) * density(24) 
  pd(24,24) = pd(24,24) - rrt(224) * density(28) 
  pd(24,28) = pd(24,28) - rrt(224) * density(24) 
  pd(02,02) = pd(02,02) + rrt(225) * density(24) 
  pd(02,24) = pd(02,24) + rrt(225) * density(02) 
  pd(24,02) = pd(24,02) - rrt(225) * density(24) 
  pd(24,24) = pd(24,24) - rrt(225) * density(02) 
  pd(02,24) = pd(02,24) + rrt(226) * density(24) * 2.0d0
  pd(24,24) = pd(24,24) - rrt(226) * density(24) * 4.0d0
  pd(32,24) = pd(32,24) + rrt(226) * density(24) * 2.0d0
  pd(35,24) = pd(35,24) + rrt(226) * density(24) * 2.0d0
  pd(24,24) = pd(24,24) - rrt(227) * density(24) * 4.0d0
  pd(32,24) = pd(32,24) + rrt(227) * density(24) * 2.0d0
  pd(37,24) = pd(37,24) + rrt(227) * density(24) * 2.0d0
  pd(24,24) = pd(24,24) - rrt(228) * density(29) 
  pd(24,29) = pd(24,29) - rrt(228) * density(24) 
  pd(28,24) = pd(28,24) + rrt(228) * density(29) 
  pd(28,29) = pd(28,29) + rrt(228) * density(24) 
  pd(29,24) = pd(29,24) - rrt(228) * density(29) 
  pd(29,29) = pd(29,29) - rrt(228) * density(24) 
  pd(30,24) = pd(30,24) + rrt(228) * density(29) 
  pd(30,29) = pd(30,29) + rrt(228) * density(24) 
  pd(22,22) = pd(22,22) - rrt(229) * density(24) 
  pd(22,24) = pd(22,24) - rrt(229) * density(22) 
  pd(24,22) = pd(24,22) - rrt(229) * density(24) 
  pd(24,24) = pd(24,24) - rrt(229) * density(22) 
  pd(32,22) = pd(32,22) + rrt(229) * density(24) 
  pd(32,24) = pd(32,24) + rrt(229) * density(22) 
  pd(37,22) = pd(37,22) + rrt(229) * density(24) 
  pd(37,24) = pd(37,24) + rrt(229) * density(22) 
  pd(02,22) = pd(02,22) + rrt(230) * density(28) 
  pd(02,28) = pd(02,28) + rrt(230) * density(22) 
  pd(22,22) = pd(22,22) - rrt(230) * density(28) 
  pd(22,28) = pd(22,28) - rrt(230) * density(22) 
  pd(02,22) = pd(02,22) + rrt(231) * density(28) 
  pd(02,28) = pd(02,28) + rrt(231) * density(22) 
  pd(22,22) = pd(22,22) - rrt(231) * density(28) 
  pd(22,28) = pd(22,28) - rrt(231) * density(22) 
  pd(27,22) = pd(27,22) + rrt(231) * density(28) 
  pd(27,28) = pd(27,28) + rrt(231) * density(22) 
  pd(28,22) = pd(28,22) - rrt(231) * density(28) 
  pd(28,28) = pd(28,28) - rrt(231) * density(22) 
  pd(02,02) = pd(02,02) + rrt(232) * density(22) 
  pd(02,22) = pd(02,22) + rrt(232) * density(02) 
  pd(22,02) = pd(22,02) - rrt(232) * density(22) 
  pd(22,22) = pd(22,22) - rrt(232) * density(02) 
  pd(02,22) = pd(02,22) + rrt(233) * density(22) * 2.0d0
  pd(22,22) = pd(22,22) - rrt(233) * density(22) * 4.0d0
  pd(23,22) = pd(23,22) + rrt(233) * density(22) * 2.0d0
  pd(02,22) = pd(02,22) + rrt(234) * density(22) * 2.0d0
  pd(22,22) = pd(22,22) - rrt(234) * density(22) * 4.0d0
  pd(25,22) = pd(25,22) + rrt(234) * density(22) * 2.0d0
  pd(02,22) = pd(02,22) + rrt(235) * density(22) * 2.0d0
  pd(22,22) = pd(22,22) - rrt(235) * density(22) * 2.0d0
  pd(02,22) = pd(02,22) + rrt(236) * density(29) 
  pd(02,29) = pd(02,29) + rrt(236) * density(22) 
  pd(22,22) = pd(22,22) - rrt(236) * density(29) 
  pd(22,29) = pd(22,29) - rrt(236) * density(22) 
  pd(02,03) = pd(02,03) + rrt(237) * density(22) 
  pd(02,22) = pd(02,22) + rrt(237) * density(03) 
  pd(03,03) = pd(03,03) - rrt(237) * density(22) 
  pd(03,22) = pd(03,22) - rrt(237) * density(03) 
  pd(22,03) = pd(22,03) - rrt(237) * density(22) 
  pd(22,22) = pd(22,22) - rrt(237) * density(03) 
  pd(29,03) = pd(29,03) + rrt(237) * density(22) * 2.0d0
  pd(29,22) = pd(29,22) + rrt(237) * density(03) * 2.0d0
  pd(02,01) = pd(02,01) + rrt(238) * density(22) 
  pd(02,22) = pd(02,22) + rrt(238) * density(01) 
  pd(22,01) = pd(22,01) - rrt(238) * density(22) 
  pd(22,22) = pd(22,22) - rrt(238) * density(01) 
  pd(02,22) = pd(02,22) + rrt(239) * density(24) 
  pd(02,24) = pd(02,24) + rrt(239) * density(22) 
  pd(22,22) = pd(22,22) - rrt(239) * density(24) 
  pd(22,24) = pd(22,24) - rrt(239) * density(22) 
  pd(24,22) = pd(24,22) - rrt(239) * density(24) 
  pd(24,24) = pd(24,24) - rrt(239) * density(22) 
  pd(32,22) = pd(32,22) + rrt(239) * density(24) 
  pd(32,24) = pd(32,24) + rrt(239) * density(22) 
  pd(35,22) = pd(35,22) + rrt(239) * density(24) 
  pd(35,24) = pd(35,24) + rrt(239) * density(22) 
  pd(22,22) = pd(22,22) - rrt(240) * density(24) 
  pd(22,24) = pd(22,24) - rrt(240) * density(22) 
  pd(24,22) = pd(24,22) - rrt(240) * density(24) 
  pd(24,24) = pd(24,24) - rrt(240) * density(22) 
  pd(32,22) = pd(32,22) + rrt(240) * density(24) 
  pd(32,24) = pd(32,24) + rrt(240) * density(22) 
  pd(37,22) = pd(37,22) + rrt(240) * density(24) 
  pd(37,24) = pd(37,24) + rrt(240) * density(22) 
  pd(02,15) = pd(02,15) + rrt(241) * density(22) 
  pd(02,22) = pd(02,22) + rrt(241) * density(15) 
  pd(15,15) = pd(15,15) - rrt(241) * density(22) 
  pd(15,22) = pd(15,22) - rrt(241) * density(15) 
  pd(22,15) = pd(22,15) - rrt(241) * density(22) 
  pd(22,22) = pd(22,22) - rrt(241) * density(15) 
  pd(23,15) = pd(23,15) + rrt(241) * density(22) 
  pd(23,22) = pd(23,22) + rrt(241) * density(15) 
  pd(10,16) = pd(10,16) + rrt(242) * density(22) 
  pd(10,22) = pd(10,22) + rrt(242) * density(16) 
  pd(16,16) = pd(16,16) - rrt(242) * density(22) 
  pd(16,22) = pd(16,22) - rrt(242) * density(16) 
  pd(22,16) = pd(22,16) - rrt(242) * density(22) 
  pd(22,22) = pd(22,22) - rrt(242) * density(16) 
  pd(23,16) = pd(23,16) + rrt(242) * density(22) 
  pd(23,22) = pd(23,22) + rrt(242) * density(16) 
  pd(11,17) = pd(11,17) + rrt(243) * density(22) 
  pd(11,22) = pd(11,22) + rrt(243) * density(17) 
  pd(17,17) = pd(17,17) - rrt(243) * density(22) 
  pd(17,22) = pd(17,22) - rrt(243) * density(17) 
  pd(22,17) = pd(22,17) - rrt(243) * density(22) 
  pd(22,22) = pd(22,22) - rrt(243) * density(17) 
  pd(23,17) = pd(23,17) + rrt(243) * density(22) 
  pd(23,22) = pd(23,22) + rrt(243) * density(17) 
  pd(02,22) = pd(02,22) + rrt(244) * density(22) * 2.0d0
  pd(22,22) = pd(22,22) - rrt(244) * density(22) * 4.0d0
  pd(28,22) = pd(28,22) + rrt(244) * density(22) * 4.0d0
  pd(22,22) = pd(22,22) - rrt(245) * density(29) 
  pd(22,29) = pd(22,29) - rrt(245) * density(22) 
  pd(28,22) = pd(28,22) + rrt(245) * density(29) 
  pd(28,29) = pd(28,29) + rrt(245) * density(22) 
  pd(29,22) = pd(29,22) - rrt(245) * density(29) 
  pd(29,29) = pd(29,29) - rrt(245) * density(22) 
  pd(30,22) = pd(30,22) + rrt(245) * density(29) 
  pd(30,29) = pd(30,29) + rrt(245) * density(22) 
  pd(02,02) = pd(02,02) + rrt(246) * density(23) 
  pd(02,23) = pd(02,23) + rrt(246) * density(02) 
  pd(23,02) = pd(23,02) - rrt(246) * density(23) 
  pd(23,23) = pd(23,23) - rrt(246) * density(02) 
  pd(23,23) = pd(23,23) - rrt(247) * density(29) 
  pd(23,29) = pd(23,29) - rrt(247) * density(23) 
  pd(28,23) = pd(28,23) + rrt(247) * density(29) 
  pd(28,29) = pd(28,29) + rrt(247) * density(23) 
  pd(29,23) = pd(29,23) - rrt(247) * density(29) 
  pd(29,29) = pd(29,29) - rrt(247) * density(23) 
  pd(30,23) = pd(30,23) + rrt(247) * density(29) 
  pd(30,29) = pd(30,29) + rrt(247) * density(23) 
  pd(23,23) = pd(23,23) - rrt(248) * density(28) 
  pd(23,28) = pd(23,28) - rrt(248) * density(23) 
  pd(24,23) = pd(24,23) + rrt(248) * density(28) 
  pd(24,28) = pd(24,28) + rrt(248) * density(23) 
  pd(23,02) = pd(23,02) - rrt(249) * density(23) 
  pd(23,23) = pd(23,23) - rrt(249) * density(02) 
  pd(25,02) = pd(25,02) + rrt(249) * density(23) 
  pd(25,23) = pd(25,23) + rrt(249) * density(02) 
  pd(02,22) = pd(02,22) + rrt(250) * density(23) 
  pd(02,23) = pd(02,23) + rrt(250) * density(22) 
  pd(22,22) = pd(22,22) - rrt(250) * density(23) 
  pd(22,23) = pd(22,23) - rrt(250) * density(22) 
  pd(23,22) = pd(23,22) - rrt(250) * density(23) 
  pd(23,23) = pd(23,23) - rrt(250) * density(22) 
  pd(25,22) = pd(25,22) + rrt(250) * density(23) 
  pd(25,23) = pd(25,23) + rrt(250) * density(22) 
  pd(24,02) = pd(24,02) + rrt(251) * density(25) 
  pd(24,25) = pd(24,25) + rrt(251) * density(02) 
  pd(25,02) = pd(25,02) - rrt(251) * density(25) 
  pd(25,25) = pd(25,25) - rrt(251) * density(02) 
  pd(23,25) = pd(23,25) + rrt(252) * density(28) 
  pd(23,28) = pd(23,28) + rrt(252) * density(25) 
  pd(25,25) = pd(25,25) - rrt(252) * density(28) 
  pd(25,28) = pd(25,28) - rrt(252) * density(25) 
  pd(02,02) = pd(02,02) + rrt(253) * density(25) 
  pd(02,25) = pd(02,25) + rrt(253) * density(02) 
  pd(25,02) = pd(25,02) - rrt(253) * density(25) 
  pd(25,25) = pd(25,25) - rrt(253) * density(02) 
  pd(23,02) = pd(23,02) + rrt(254) * density(25) 
  pd(23,25) = pd(23,25) + rrt(254) * density(02) 
  pd(25,02) = pd(25,02) - rrt(254) * density(25) 
  pd(25,25) = pd(25,25) - rrt(254) * density(02) 
  pd(25,25) = pd(25,25) - rrt(255) * density(29) 
  pd(25,29) = pd(25,29) - rrt(255) * density(25) 
  pd(28,25) = pd(28,25) + rrt(255) * density(29) 
  pd(28,29) = pd(28,29) + rrt(255) * density(25) 
  pd(29,25) = pd(29,25) - rrt(255) * density(29) 
  pd(29,29) = pd(29,29) - rrt(255) * density(25) 
  pd(30,25) = pd(30,25) + rrt(255) * density(29) 
  pd(30,29) = pd(30,29) + rrt(255) * density(25) 
  pd(02,10) = pd(02,10) + rrt(256) * density(28) 
  pd(02,28) = pd(02,28) + rrt(256) * density(10) 
  pd(10,10) = pd(10,10) - rrt(256) * density(28) 
  pd(10,28) = pd(10,28) - rrt(256) * density(10) 
  pd(10,11) = pd(10,11) + rrt(257) * density(28) 
  pd(10,28) = pd(10,28) + rrt(257) * density(11) 
  pd(11,11) = pd(11,11) - rrt(257) * density(28) 
  pd(11,28) = pd(11,28) - rrt(257) * density(11) 
  pd(11,12) = pd(11,12) + rrt(258) * density(28) 
  pd(11,28) = pd(11,28) + rrt(258) * density(12) 
  pd(12,12) = pd(12,12) - rrt(258) * density(28) 
  pd(12,28) = pd(12,28) - rrt(258) * density(12) 
  pd(12,13) = pd(12,13) + rrt(259) * density(28) 
  pd(12,28) = pd(12,28) + rrt(259) * density(13) 
  pd(13,13) = pd(13,13) - rrt(259) * density(28) 
  pd(13,28) = pd(13,28) - rrt(259) * density(13) 
  pd(13,14) = pd(13,14) + rrt(260) * density(28) 
  pd(13,28) = pd(13,28) + rrt(260) * density(14) 
  pd(14,14) = pd(14,14) - rrt(260) * density(28) 
  pd(14,28) = pd(14,28) - rrt(260) * density(14) 
  pd(14,15) = pd(14,15) + rrt(261) * density(28) 
  pd(14,28) = pd(14,28) + rrt(261) * density(15) 
  pd(15,15) = pd(15,15) - rrt(261) * density(28) 
  pd(15,28) = pd(15,28) - rrt(261) * density(15) 
  pd(15,16) = pd(15,16) + rrt(262) * density(28) 
  pd(15,28) = pd(15,28) + rrt(262) * density(16) 
  pd(16,16) = pd(16,16) - rrt(262) * density(28) 
  pd(16,28) = pd(16,28) - rrt(262) * density(16) 
  pd(16,17) = pd(16,17) + rrt(263) * density(28) 
  pd(16,28) = pd(16,28) + rrt(263) * density(17) 
  pd(17,17) = pd(17,17) - rrt(263) * density(28) 
  pd(17,28) = pd(17,28) - rrt(263) * density(17) 
  pd(02,02) = pd(02,02) + rrt(264) * density(10) 
  pd(02,10) = pd(02,10) + rrt(264) * density(02) 
  pd(10,02) = pd(10,02) - rrt(264) * density(10) 
  pd(10,10) = pd(10,10) - rrt(264) * density(02) 
  pd(10,02) = pd(10,02) + rrt(265) * density(11) 
  pd(10,11) = pd(10,11) + rrt(265) * density(02) 
  pd(11,02) = pd(11,02) - rrt(265) * density(11) 
  pd(11,11) = pd(11,11) - rrt(265) * density(02) 
  pd(11,02) = pd(11,02) + rrt(266) * density(12) 
  pd(11,12) = pd(11,12) + rrt(266) * density(02) 
  pd(12,02) = pd(12,02) - rrt(266) * density(12) 
  pd(12,12) = pd(12,12) - rrt(266) * density(02) 
  pd(12,02) = pd(12,02) + rrt(267) * density(13) 
  pd(12,13) = pd(12,13) + rrt(267) * density(02) 
  pd(13,02) = pd(13,02) - rrt(267) * density(13) 
  pd(13,13) = pd(13,13) - rrt(267) * density(02) 
  pd(13,02) = pd(13,02) + rrt(268) * density(14) 
  pd(13,14) = pd(13,14) + rrt(268) * density(02) 
  pd(14,02) = pd(14,02) - rrt(268) * density(14) 
  pd(14,14) = pd(14,14) - rrt(268) * density(02) 
  pd(14,02) = pd(14,02) + rrt(269) * density(15) 
  pd(14,15) = pd(14,15) + rrt(269) * density(02) 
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
  pd(02,03) = pd(02,03) + rrt(272) * density(10) 
  pd(02,10) = pd(02,10) + rrt(272) * density(03) 
  pd(10,03) = pd(10,03) - rrt(272) * density(10) 
  pd(10,10) = pd(10,10) - rrt(272) * density(03) 
  pd(10,03) = pd(10,03) + rrt(273) * density(11) 
  pd(10,11) = pd(10,11) + rrt(273) * density(03) 
  pd(11,03) = pd(11,03) - rrt(273) * density(11) 
  pd(11,11) = pd(11,11) - rrt(273) * density(03) 
  pd(11,03) = pd(11,03) + rrt(274) * density(12) 
  pd(11,12) = pd(11,12) + rrt(274) * density(03) 
  pd(12,03) = pd(12,03) - rrt(274) * density(12) 
  pd(12,12) = pd(12,12) - rrt(274) * density(03) 
  pd(12,03) = pd(12,03) + rrt(275) * density(13) 
  pd(12,13) = pd(12,13) + rrt(275) * density(03) 
  pd(13,03) = pd(13,03) - rrt(275) * density(13) 
  pd(13,13) = pd(13,13) - rrt(275) * density(03) 
  pd(13,03) = pd(13,03) + rrt(276) * density(14) 
  pd(13,14) = pd(13,14) + rrt(276) * density(03) 
  pd(14,03) = pd(14,03) - rrt(276) * density(14) 
  pd(14,14) = pd(14,14) - rrt(276) * density(03) 
  pd(14,03) = pd(14,03) + rrt(277) * density(15) 
  pd(14,15) = pd(14,15) + rrt(277) * density(03) 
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
  pd(02,10) = pd(02,10) + rrt(280) * density(29) 
  pd(02,29) = pd(02,29) + rrt(280) * density(10) 
  pd(10,10) = pd(10,10) - rrt(280) * density(29) 
  pd(10,29) = pd(10,29) - rrt(280) * density(10) 
  pd(10,11) = pd(10,11) + rrt(281) * density(29) 
  pd(10,29) = pd(10,29) + rrt(281) * density(11) 
  pd(11,11) = pd(11,11) - rrt(281) * density(29) 
  pd(11,29) = pd(11,29) - rrt(281) * density(11) 
  pd(11,12) = pd(11,12) + rrt(282) * density(29) 
  pd(11,29) = pd(11,29) + rrt(282) * density(12) 
  pd(12,12) = pd(12,12) - rrt(282) * density(29) 
  pd(12,29) = pd(12,29) - rrt(282) * density(12) 
  pd(12,13) = pd(12,13) + rrt(283) * density(29) 
  pd(12,29) = pd(12,29) + rrt(283) * density(13) 
  pd(13,13) = pd(13,13) - rrt(283) * density(29) 
  pd(13,29) = pd(13,29) - rrt(283) * density(13) 
  pd(13,14) = pd(13,14) + rrt(284) * density(29) 
  pd(13,29) = pd(13,29) + rrt(284) * density(14) 
  pd(14,14) = pd(14,14) - rrt(284) * density(29) 
  pd(14,29) = pd(14,29) - rrt(284) * density(14) 
  pd(14,15) = pd(14,15) + rrt(285) * density(29) 
  pd(14,29) = pd(14,29) + rrt(285) * density(15) 
  pd(15,15) = pd(15,15) - rrt(285) * density(29) 
  pd(15,29) = pd(15,29) - rrt(285) * density(15) 
  pd(15,16) = pd(15,16) + rrt(286) * density(29) 
  pd(15,29) = pd(15,29) + rrt(286) * density(16) 
  pd(16,16) = pd(16,16) - rrt(286) * density(29) 
  pd(16,29) = pd(16,29) - rrt(286) * density(16) 
  pd(16,17) = pd(16,17) + rrt(287) * density(29) 
  pd(16,29) = pd(16,29) + rrt(287) * density(17) 
  pd(17,17) = pd(17,17) - rrt(287) * density(29) 
  pd(17,29) = pd(17,29) - rrt(287) * density(17) 
  pd(03,03) = pd(03,03) + rrt(288) * density(07) 
  pd(03,07) = pd(03,07) + rrt(288) * density(03) 
  pd(07,03) = pd(07,03) - rrt(288) * density(07) 
  pd(07,07) = pd(07,07) - rrt(288) * density(03) 
  pd(07,03) = pd(07,03) + rrt(289) * density(08) 
  pd(07,08) = pd(07,08) + rrt(289) * density(03) 
  pd(08,03) = pd(08,03) - rrt(289) * density(08) 
  pd(08,08) = pd(08,08) - rrt(289) * density(03) 
  pd(08,03) = pd(08,03) + rrt(290) * density(09) 
  pd(08,09) = pd(08,09) + rrt(290) * density(03) 
  pd(09,03) = pd(09,03) - rrt(290) * density(09) 
  pd(09,09) = pd(09,09) - rrt(290) * density(03) 
  pd(03,02) = pd(03,02) + rrt(291) * density(07) 
  pd(03,07) = pd(03,07) + rrt(291) * density(02) 
  pd(07,02) = pd(07,02) - rrt(291) * density(07) 
  pd(07,07) = pd(07,07) - rrt(291) * density(02) 
  pd(07,02) = pd(07,02) + rrt(292) * density(08) 
  pd(07,08) = pd(07,08) + rrt(292) * density(02) 
  pd(08,02) = pd(08,02) - rrt(292) * density(08) 
  pd(08,08) = pd(08,08) - rrt(292) * density(02) 
  pd(08,02) = pd(08,02) + rrt(293) * density(09) 
  pd(08,09) = pd(08,09) + rrt(293) * density(02) 
  pd(09,02) = pd(09,02) - rrt(293) * density(09) 
  pd(09,09) = pd(09,09) - rrt(293) * density(02) 
  pd(03,07) = pd(03,07) + rrt(294) * density(29) 
  pd(03,29) = pd(03,29) + rrt(294) * density(07) 
  pd(07,07) = pd(07,07) - rrt(294) * density(29) 
  pd(07,29) = pd(07,29) - rrt(294) * density(07) 
  pd(07,08) = pd(07,08) + rrt(295) * density(29) 
  pd(07,29) = pd(07,29) + rrt(295) * density(08) 
  pd(08,08) = pd(08,08) - rrt(295) * density(29) 
  pd(08,29) = pd(08,29) - rrt(295) * density(08) 
  pd(08,09) = pd(08,09) + rrt(296) * density(29) 
  pd(08,29) = pd(08,29) + rrt(296) * density(09) 
  pd(09,09) = pd(09,09) - rrt(296) * density(29) 
  pd(09,29) = pd(09,29) - rrt(296) * density(09) 
  pd(02,10) = pd(02,10) + rrt(297) * density(10) * 2.0d0
  pd(10,10) = pd(10,10) - rrt(297) * density(10) * 4.0d0
  pd(11,10) = pd(11,10) + rrt(297) * density(10) * 2.0d0
  pd(02,10) = pd(02,10) + rrt(298) * density(11) 
  pd(02,11) = pd(02,11) + rrt(298) * density(10) 
  pd(10,10) = pd(10,10) - rrt(298) * density(11) 
  pd(10,11) = pd(10,11) - rrt(298) * density(10) 
  pd(11,10) = pd(11,10) - rrt(298) * density(11) 
  pd(11,11) = pd(11,11) - rrt(298) * density(10) 
  pd(12,10) = pd(12,10) + rrt(298) * density(11) 
  pd(12,11) = pd(12,11) + rrt(298) * density(10) 
  pd(02,10) = pd(02,10) + rrt(299) * density(12) 
  pd(02,12) = pd(02,12) + rrt(299) * density(10) 
  pd(10,10) = pd(10,10) - rrt(299) * density(12) 
  pd(10,12) = pd(10,12) - rrt(299) * density(10) 
  pd(12,10) = pd(12,10) - rrt(299) * density(12) 
  pd(12,12) = pd(12,12) - rrt(299) * density(10) 
  pd(13,10) = pd(13,10) + rrt(299) * density(12) 
  pd(13,12) = pd(13,12) + rrt(299) * density(10) 
  pd(02,10) = pd(02,10) + rrt(300) * density(13) 
  pd(02,13) = pd(02,13) + rrt(300) * density(10) 
  pd(10,10) = pd(10,10) - rrt(300) * density(13) 
  pd(10,13) = pd(10,13) - rrt(300) * density(10) 
  pd(13,10) = pd(13,10) - rrt(300) * density(13) 
  pd(13,13) = pd(13,13) - rrt(300) * density(10) 
  pd(14,10) = pd(14,10) + rrt(300) * density(13) 
  pd(14,13) = pd(14,13) + rrt(300) * density(10) 
  pd(02,10) = pd(02,10) + rrt(301) * density(14) 
  pd(02,14) = pd(02,14) + rrt(301) * density(10) 
  pd(10,10) = pd(10,10) - rrt(301) * density(14) 
  pd(10,14) = pd(10,14) - rrt(301) * density(10) 
  pd(14,10) = pd(14,10) - rrt(301) * density(14) 
  pd(14,14) = pd(14,14) - rrt(301) * density(10) 
  pd(15,10) = pd(15,10) + rrt(301) * density(14) 
  pd(15,14) = pd(15,14) + rrt(301) * density(10) 
  pd(02,10) = pd(02,10) + rrt(302) * density(15) 
  pd(02,15) = pd(02,15) + rrt(302) * density(10) 
  pd(10,10) = pd(10,10) - rrt(302) * density(15) 
  pd(10,15) = pd(10,15) - rrt(302) * density(10) 
  pd(15,10) = pd(15,10) - rrt(302) * density(15) 
  pd(15,15) = pd(15,15) - rrt(302) * density(10) 
  pd(16,10) = pd(16,10) + rrt(302) * density(15) 
  pd(16,15) = pd(16,15) + rrt(302) * density(10) 
  pd(02,10) = pd(02,10) + rrt(303) * density(16) 
  pd(02,16) = pd(02,16) + rrt(303) * density(10) 
  pd(10,10) = pd(10,10) - rrt(303) * density(16) 
  pd(10,16) = pd(10,16) - rrt(303) * density(10) 
  pd(16,10) = pd(16,10) - rrt(303) * density(16) 
  pd(16,16) = pd(16,16) - rrt(303) * density(10) 
  pd(17,10) = pd(17,10) + rrt(303) * density(16) 
  pd(17,16) = pd(17,16) + rrt(303) * density(10) 
  pd(02,02) = pd(02,02) - rrt(304) * density(11) 
  pd(02,11) = pd(02,11) - rrt(304) * density(02) 
  pd(10,02) = pd(10,02) + rrt(304) * density(11) * 2.0d0
  pd(10,11) = pd(10,11) + rrt(304) * density(02) * 2.0d0
  pd(11,02) = pd(11,02) - rrt(304) * density(11) 
  pd(11,11) = pd(11,11) - rrt(304) * density(02) 
  pd(10,11) = pd(10,11) + rrt(305) * density(11) * 2.0d0
  pd(11,11) = pd(11,11) - rrt(305) * density(11) * 4.0d0
  pd(12,11) = pd(12,11) + rrt(305) * density(11) * 2.0d0
  pd(10,11) = pd(10,11) + rrt(306) * density(12) 
  pd(10,12) = pd(10,12) + rrt(306) * density(11) 
  pd(11,11) = pd(11,11) - rrt(306) * density(12) 
  pd(11,12) = pd(11,12) - rrt(306) * density(11) 
  pd(12,11) = pd(12,11) - rrt(306) * density(12) 
  pd(12,12) = pd(12,12) - rrt(306) * density(11) 
  pd(13,11) = pd(13,11) + rrt(306) * density(12) 
  pd(13,12) = pd(13,12) + rrt(306) * density(11) 
  pd(10,11) = pd(10,11) + rrt(307) * density(13) 
  pd(10,13) = pd(10,13) + rrt(307) * density(11) 
  pd(11,11) = pd(11,11) - rrt(307) * density(13) 
  pd(11,13) = pd(11,13) - rrt(307) * density(11) 
  pd(13,11) = pd(13,11) - rrt(307) * density(13) 
  pd(13,13) = pd(13,13) - rrt(307) * density(11) 
  pd(14,11) = pd(14,11) + rrt(307) * density(13) 
  pd(14,13) = pd(14,13) + rrt(307) * density(11) 
  pd(10,11) = pd(10,11) + rrt(308) * density(14) 
  pd(10,14) = pd(10,14) + rrt(308) * density(11) 
  pd(11,11) = pd(11,11) - rrt(308) * density(14) 
  pd(11,14) = pd(11,14) - rrt(308) * density(11) 
  pd(14,11) = pd(14,11) - rrt(308) * density(14) 
  pd(14,14) = pd(14,14) - rrt(308) * density(11) 
  pd(15,11) = pd(15,11) + rrt(308) * density(14) 
  pd(15,14) = pd(15,14) + rrt(308) * density(11) 
  pd(10,11) = pd(10,11) + rrt(309) * density(15) 
  pd(10,15) = pd(10,15) + rrt(309) * density(11) 
  pd(11,11) = pd(11,11) - rrt(309) * density(15) 
  pd(11,15) = pd(11,15) - rrt(309) * density(11) 
  pd(15,11) = pd(15,11) - rrt(309) * density(15) 
  pd(15,15) = pd(15,15) - rrt(309) * density(11) 
  pd(16,11) = pd(16,11) + rrt(309) * density(15) 
  pd(16,15) = pd(16,15) + rrt(309) * density(11) 
  pd(10,11) = pd(10,11) + rrt(310) * density(16) 
  pd(10,16) = pd(10,16) + rrt(310) * density(11) 
  pd(11,11) = pd(11,11) - rrt(310) * density(16) 
  pd(11,16) = pd(11,16) - rrt(310) * density(11) 
  pd(16,11) = pd(16,11) - rrt(310) * density(16) 
  pd(16,16) = pd(16,16) - rrt(310) * density(11) 
  pd(17,11) = pd(17,11) + rrt(310) * density(16) 
  pd(17,16) = pd(17,16) + rrt(310) * density(11) 
  pd(02,02) = pd(02,02) - rrt(311) * density(12) 
  pd(02,12) = pd(02,12) - rrt(311) * density(02) 
  pd(10,02) = pd(10,02) + rrt(311) * density(12) 
  pd(10,12) = pd(10,12) + rrt(311) * density(02) 
  pd(11,02) = pd(11,02) + rrt(311) * density(12) 
  pd(11,12) = pd(11,12) + rrt(311) * density(02) 
  pd(12,02) = pd(12,02) - rrt(311) * density(12) 
  pd(12,12) = pd(12,12) - rrt(311) * density(02) 
  pd(10,10) = pd(10,10) - rrt(312) * density(12) 
  pd(10,12) = pd(10,12) - rrt(312) * density(10) 
  pd(11,10) = pd(11,10) + rrt(312) * density(12) * 2.0d0
  pd(11,12) = pd(11,12) + rrt(312) * density(10) * 2.0d0
  pd(12,10) = pd(12,10) - rrt(312) * density(12) 
  pd(12,12) = pd(12,12) - rrt(312) * density(10) 
  pd(11,12) = pd(11,12) + rrt(313) * density(12) * 2.0d0
  pd(12,12) = pd(12,12) - rrt(313) * density(12) * 4.0d0
  pd(13,12) = pd(13,12) + rrt(313) * density(12) * 2.0d0
  pd(11,12) = pd(11,12) + rrt(314) * density(13) 
  pd(11,13) = pd(11,13) + rrt(314) * density(12) 
  pd(12,12) = pd(12,12) - rrt(314) * density(13) 
  pd(12,13) = pd(12,13) - rrt(314) * density(12) 
  pd(13,12) = pd(13,12) - rrt(314) * density(13) 
  pd(13,13) = pd(13,13) - rrt(314) * density(12) 
  pd(14,12) = pd(14,12) + rrt(314) * density(13) 
  pd(14,13) = pd(14,13) + rrt(314) * density(12) 
  pd(11,12) = pd(11,12) + rrt(315) * density(14) 
  pd(11,14) = pd(11,14) + rrt(315) * density(12) 
  pd(12,12) = pd(12,12) - rrt(315) * density(14) 
  pd(12,14) = pd(12,14) - rrt(315) * density(12) 
  pd(14,12) = pd(14,12) - rrt(315) * density(14) 
  pd(14,14) = pd(14,14) - rrt(315) * density(12) 
  pd(15,12) = pd(15,12) + rrt(315) * density(14) 
  pd(15,14) = pd(15,14) + rrt(315) * density(12) 
  pd(11,12) = pd(11,12) + rrt(316) * density(15) 
  pd(11,15) = pd(11,15) + rrt(316) * density(12) 
  pd(12,12) = pd(12,12) - rrt(316) * density(15) 
  pd(12,15) = pd(12,15) - rrt(316) * density(12) 
  pd(15,12) = pd(15,12) - rrt(316) * density(15) 
  pd(15,15) = pd(15,15) - rrt(316) * density(12) 
  pd(16,12) = pd(16,12) + rrt(316) * density(15) 
  pd(16,15) = pd(16,15) + rrt(316) * density(12) 
  pd(11,12) = pd(11,12) + rrt(317) * density(16) 
  pd(11,16) = pd(11,16) + rrt(317) * density(12) 
  pd(12,12) = pd(12,12) - rrt(317) * density(16) 
  pd(12,16) = pd(12,16) - rrt(317) * density(12) 
  pd(16,12) = pd(16,12) - rrt(317) * density(16) 
  pd(16,16) = pd(16,16) - rrt(317) * density(12) 
  pd(17,12) = pd(17,12) + rrt(317) * density(16) 
  pd(17,16) = pd(17,16) + rrt(317) * density(12) 
  pd(02,02) = pd(02,02) - rrt(318) * density(13) 
  pd(02,13) = pd(02,13) - rrt(318) * density(02) 
  pd(10,02) = pd(10,02) + rrt(318) * density(13) 
  pd(10,13) = pd(10,13) + rrt(318) * density(02) 
  pd(12,02) = pd(12,02) + rrt(318) * density(13) 
  pd(12,13) = pd(12,13) + rrt(318) * density(02) 
  pd(13,02) = pd(13,02) - rrt(318) * density(13) 
  pd(13,13) = pd(13,13) - rrt(318) * density(02) 
  pd(10,10) = pd(10,10) - rrt(319) * density(13) 
  pd(10,13) = pd(10,13) - rrt(319) * density(10) 
  pd(11,10) = pd(11,10) + rrt(319) * density(13) 
  pd(11,13) = pd(11,13) + rrt(319) * density(10) 
  pd(12,10) = pd(12,10) + rrt(319) * density(13) 
  pd(12,13) = pd(12,13) + rrt(319) * density(10) 
  pd(13,10) = pd(13,10) - rrt(319) * density(13) 
  pd(13,13) = pd(13,13) - rrt(319) * density(10) 
  pd(11,11) = pd(11,11) - rrt(320) * density(13) 
  pd(11,13) = pd(11,13) - rrt(320) * density(11) 
  pd(12,11) = pd(12,11) + rrt(320) * density(13) * 2.0d0
  pd(12,13) = pd(12,13) + rrt(320) * density(11) * 2.0d0
  pd(13,11) = pd(13,11) - rrt(320) * density(13) 
  pd(13,13) = pd(13,13) - rrt(320) * density(11) 
  pd(12,13) = pd(12,13) + rrt(321) * density(13) * 2.0d0
  pd(13,13) = pd(13,13) - rrt(321) * density(13) * 4.0d0
  pd(14,13) = pd(14,13) + rrt(321) * density(13) * 2.0d0
  pd(12,13) = pd(12,13) + rrt(322) * density(14) 
  pd(12,14) = pd(12,14) + rrt(322) * density(13) 
  pd(13,13) = pd(13,13) - rrt(322) * density(14) 
  pd(13,14) = pd(13,14) - rrt(322) * density(13) 
  pd(14,13) = pd(14,13) - rrt(322) * density(14) 
  pd(14,14) = pd(14,14) - rrt(322) * density(13) 
  pd(15,13) = pd(15,13) + rrt(322) * density(14) 
  pd(15,14) = pd(15,14) + rrt(322) * density(13) 
  pd(12,13) = pd(12,13) + rrt(323) * density(15) 
  pd(12,15) = pd(12,15) + rrt(323) * density(13) 
  pd(13,13) = pd(13,13) - rrt(323) * density(15) 
  pd(13,15) = pd(13,15) - rrt(323) * density(13) 
  pd(15,13) = pd(15,13) - rrt(323) * density(15) 
  pd(15,15) = pd(15,15) - rrt(323) * density(13) 
  pd(16,13) = pd(16,13) + rrt(323) * density(15) 
  pd(16,15) = pd(16,15) + rrt(323) * density(13) 
  pd(12,13) = pd(12,13) + rrt(324) * density(16) 
  pd(12,16) = pd(12,16) + rrt(324) * density(13) 
  pd(13,13) = pd(13,13) - rrt(324) * density(16) 
  pd(13,16) = pd(13,16) - rrt(324) * density(13) 
  pd(16,13) = pd(16,13) - rrt(324) * density(16) 
  pd(16,16) = pd(16,16) - rrt(324) * density(13) 
  pd(17,13) = pd(17,13) + rrt(324) * density(16) 
  pd(17,16) = pd(17,16) + rrt(324) * density(13) 
  pd(02,02) = pd(02,02) - rrt(325) * density(14) 
  pd(02,14) = pd(02,14) - rrt(325) * density(02) 
  pd(10,02) = pd(10,02) + rrt(325) * density(14) 
  pd(10,14) = pd(10,14) + rrt(325) * density(02) 
  pd(13,02) = pd(13,02) + rrt(325) * density(14) 
  pd(13,14) = pd(13,14) + rrt(325) * density(02) 
  pd(14,02) = pd(14,02) - rrt(325) * density(14) 
  pd(14,14) = pd(14,14) - rrt(325) * density(02) 
  pd(10,10) = pd(10,10) - rrt(326) * density(14) 
  pd(10,14) = pd(10,14) - rrt(326) * density(10) 
  pd(11,10) = pd(11,10) + rrt(326) * density(14) 
  pd(11,14) = pd(11,14) + rrt(326) * density(10) 
  pd(13,10) = pd(13,10) + rrt(326) * density(14) 
  pd(13,14) = pd(13,14) + rrt(326) * density(10) 
  pd(14,10) = pd(14,10) - rrt(326) * density(14) 
  pd(14,14) = pd(14,14) - rrt(326) * density(10) 
  pd(11,11) = pd(11,11) - rrt(327) * density(14) 
  pd(11,14) = pd(11,14) - rrt(327) * density(11) 
  pd(12,11) = pd(12,11) + rrt(327) * density(14) 
  pd(12,14) = pd(12,14) + rrt(327) * density(11) 
  pd(13,11) = pd(13,11) + rrt(327) * density(14) 
  pd(13,14) = pd(13,14) + rrt(327) * density(11) 
  pd(14,11) = pd(14,11) - rrt(327) * density(14) 
  pd(14,14) = pd(14,14) - rrt(327) * density(11) 
  pd(12,12) = pd(12,12) - rrt(328) * density(14) 
  pd(12,14) = pd(12,14) - rrt(328) * density(12) 
  pd(13,12) = pd(13,12) + rrt(328) * density(14) * 2.0d0
  pd(13,14) = pd(13,14) + rrt(328) * density(12) * 2.0d0
  pd(14,12) = pd(14,12) - rrt(328) * density(14) 
  pd(14,14) = pd(14,14) - rrt(328) * density(12) 
  pd(13,14) = pd(13,14) + rrt(329) * density(14) * 2.0d0
  pd(14,14) = pd(14,14) - rrt(329) * density(14) * 4.0d0
  pd(15,14) = pd(15,14) + rrt(329) * density(14) * 2.0d0
  pd(13,14) = pd(13,14) + rrt(330) * density(15) 
  pd(13,15) = pd(13,15) + rrt(330) * density(14) 
  pd(14,14) = pd(14,14) - rrt(330) * density(15) 
  pd(14,15) = pd(14,15) - rrt(330) * density(14) 
  pd(15,14) = pd(15,14) - rrt(330) * density(15) 
  pd(15,15) = pd(15,15) - rrt(330) * density(14) 
  pd(16,14) = pd(16,14) + rrt(330) * density(15) 
  pd(16,15) = pd(16,15) + rrt(330) * density(14) 
  pd(13,14) = pd(13,14) + rrt(331) * density(16) 
  pd(13,16) = pd(13,16) + rrt(331) * density(14) 
  pd(14,14) = pd(14,14) - rrt(331) * density(16) 
  pd(14,16) = pd(14,16) - rrt(331) * density(14) 
  pd(16,14) = pd(16,14) - rrt(331) * density(16) 
  pd(16,16) = pd(16,16) - rrt(331) * density(14) 
  pd(17,14) = pd(17,14) + rrt(331) * density(16) 
  pd(17,16) = pd(17,16) + rrt(331) * density(14) 
  pd(02,02) = pd(02,02) - rrt(332) * density(15) 
  pd(02,15) = pd(02,15) - rrt(332) * density(02) 
  pd(10,02) = pd(10,02) + rrt(332) * density(15) 
  pd(10,15) = pd(10,15) + rrt(332) * density(02) 
  pd(14,02) = pd(14,02) + rrt(332) * density(15) 
  pd(14,15) = pd(14,15) + rrt(332) * density(02) 
  pd(15,02) = pd(15,02) - rrt(332) * density(15) 
  pd(15,15) = pd(15,15) - rrt(332) * density(02) 
  pd(10,10) = pd(10,10) - rrt(333) * density(15) 
  pd(10,15) = pd(10,15) - rrt(333) * density(10) 
  pd(11,10) = pd(11,10) + rrt(333) * density(15) 
  pd(11,15) = pd(11,15) + rrt(333) * density(10) 
  pd(14,10) = pd(14,10) + rrt(333) * density(15) 
  pd(14,15) = pd(14,15) + rrt(333) * density(10) 
  pd(15,10) = pd(15,10) - rrt(333) * density(15) 
  pd(15,15) = pd(15,15) - rrt(333) * density(10) 
  pd(11,11) = pd(11,11) - rrt(334) * density(15) 
  pd(11,15) = pd(11,15) - rrt(334) * density(11) 
  pd(12,11) = pd(12,11) + rrt(334) * density(15) 
  pd(12,15) = pd(12,15) + rrt(334) * density(11) 
  pd(14,11) = pd(14,11) + rrt(334) * density(15) 
  pd(14,15) = pd(14,15) + rrt(334) * density(11) 
  pd(15,11) = pd(15,11) - rrt(334) * density(15) 
  pd(15,15) = pd(15,15) - rrt(334) * density(11) 
  pd(12,12) = pd(12,12) - rrt(335) * density(15) 
  pd(12,15) = pd(12,15) - rrt(335) * density(12) 
  pd(13,12) = pd(13,12) + rrt(335) * density(15) 
  pd(13,15) = pd(13,15) + rrt(335) * density(12) 
  pd(14,12) = pd(14,12) + rrt(335) * density(15) 
  pd(14,15) = pd(14,15) + rrt(335) * density(12) 
  pd(15,12) = pd(15,12) - rrt(335) * density(15) 
  pd(15,15) = pd(15,15) - rrt(335) * density(12) 
  pd(13,13) = pd(13,13) - rrt(336) * density(15) 
  pd(13,15) = pd(13,15) - rrt(336) * density(13) 
  pd(14,13) = pd(14,13) + rrt(336) * density(15) * 2.0d0
  pd(14,15) = pd(14,15) + rrt(336) * density(13) * 2.0d0
  pd(15,13) = pd(15,13) - rrt(336) * density(15) 
  pd(15,15) = pd(15,15) - rrt(336) * density(13) 
  pd(14,15) = pd(14,15) + rrt(337) * density(15) * 2.0d0
  pd(15,15) = pd(15,15) - rrt(337) * density(15) * 4.0d0
  pd(16,15) = pd(16,15) + rrt(337) * density(15) * 2.0d0
  pd(14,15) = pd(14,15) + rrt(338) * density(16) 
  pd(14,16) = pd(14,16) + rrt(338) * density(15) 
  pd(15,15) = pd(15,15) - rrt(338) * density(16) 
  pd(15,16) = pd(15,16) - rrt(338) * density(15) 
  pd(16,15) = pd(16,15) - rrt(338) * density(16) 
  pd(16,16) = pd(16,16) - rrt(338) * density(15) 
  pd(17,15) = pd(17,15) + rrt(338) * density(16) 
  pd(17,16) = pd(17,16) + rrt(338) * density(15) 
  pd(02,02) = pd(02,02) - rrt(339) * density(16) 
  pd(02,16) = pd(02,16) - rrt(339) * density(02) 
  pd(10,02) = pd(10,02) + rrt(339) * density(16) 
  pd(10,16) = pd(10,16) + rrt(339) * density(02) 
  pd(15,02) = pd(15,02) + rrt(339) * density(16) 
  pd(15,16) = pd(15,16) + rrt(339) * density(02) 
  pd(16,02) = pd(16,02) - rrt(339) * density(16) 
  pd(16,16) = pd(16,16) - rrt(339) * density(02) 
  pd(10,10) = pd(10,10) - rrt(340) * density(16) 
  pd(10,16) = pd(10,16) - rrt(340) * density(10) 
  pd(11,10) = pd(11,10) + rrt(340) * density(16) 
  pd(11,16) = pd(11,16) + rrt(340) * density(10) 
  pd(15,10) = pd(15,10) + rrt(340) * density(16) 
  pd(15,16) = pd(15,16) + rrt(340) * density(10) 
  pd(16,10) = pd(16,10) - rrt(340) * density(16) 
  pd(16,16) = pd(16,16) - rrt(340) * density(10) 
  pd(11,11) = pd(11,11) - rrt(341) * density(16) 
  pd(11,16) = pd(11,16) - rrt(341) * density(11) 
  pd(12,11) = pd(12,11) + rrt(341) * density(16) 
  pd(12,16) = pd(12,16) + rrt(341) * density(11) 
  pd(15,11) = pd(15,11) + rrt(341) * density(16) 
  pd(15,16) = pd(15,16) + rrt(341) * density(11) 
  pd(16,11) = pd(16,11) - rrt(341) * density(16) 
  pd(16,16) = pd(16,16) - rrt(341) * density(11) 
  pd(12,12) = pd(12,12) - rrt(342) * density(16) 
  pd(12,16) = pd(12,16) - rrt(342) * density(12) 
  pd(13,12) = pd(13,12) + rrt(342) * density(16) 
  pd(13,16) = pd(13,16) + rrt(342) * density(12) 
  pd(15,12) = pd(15,12) + rrt(342) * density(16) 
  pd(15,16) = pd(15,16) + rrt(342) * density(12) 
  pd(16,12) = pd(16,12) - rrt(342) * density(16) 
  pd(16,16) = pd(16,16) - rrt(342) * density(12) 
  pd(13,13) = pd(13,13) - rrt(343) * density(16) 
  pd(13,16) = pd(13,16) - rrt(343) * density(13) 
  pd(14,13) = pd(14,13) + rrt(343) * density(16) 
  pd(14,16) = pd(14,16) + rrt(343) * density(13) 
  pd(15,13) = pd(15,13) + rrt(343) * density(16) 
  pd(15,16) = pd(15,16) + rrt(343) * density(13) 
  pd(16,13) = pd(16,13) - rrt(343) * density(16) 
  pd(16,16) = pd(16,16) - rrt(343) * density(13) 
  pd(14,14) = pd(14,14) - rrt(344) * density(16) 
  pd(14,16) = pd(14,16) - rrt(344) * density(14) 
  pd(15,14) = pd(15,14) + rrt(344) * density(16) * 2.0d0
  pd(15,16) = pd(15,16) + rrt(344) * density(14) * 2.0d0
  pd(16,14) = pd(16,14) - rrt(344) * density(16) 
  pd(16,16) = pd(16,16) - rrt(344) * density(14) 
  pd(15,16) = pd(15,16) + rrt(345) * density(16) * 2.0d0
  pd(16,16) = pd(16,16) - rrt(345) * density(16) * 4.0d0
  pd(17,16) = pd(17,16) + rrt(345) * density(16) * 2.0d0
  pd(02,02) = pd(02,02) - rrt(346) * density(17) 
  pd(02,17) = pd(02,17) - rrt(346) * density(02) 
  pd(10,02) = pd(10,02) + rrt(346) * density(17) 
  pd(10,17) = pd(10,17) + rrt(346) * density(02) 
  pd(16,02) = pd(16,02) + rrt(346) * density(17) 
  pd(16,17) = pd(16,17) + rrt(346) * density(02) 
  pd(17,02) = pd(17,02) - rrt(346) * density(17) 
  pd(17,17) = pd(17,17) - rrt(346) * density(02) 
  pd(10,10) = pd(10,10) - rrt(347) * density(17) 
  pd(10,17) = pd(10,17) - rrt(347) * density(10) 
  pd(11,10) = pd(11,10) + rrt(347) * density(17) 
  pd(11,17) = pd(11,17) + rrt(347) * density(10) 
  pd(16,10) = pd(16,10) + rrt(347) * density(17) 
  pd(16,17) = pd(16,17) + rrt(347) * density(10) 
  pd(17,10) = pd(17,10) - rrt(347) * density(17) 
  pd(17,17) = pd(17,17) - rrt(347) * density(10) 
  pd(11,11) = pd(11,11) - rrt(348) * density(17) 
  pd(11,17) = pd(11,17) - rrt(348) * density(11) 
  pd(12,11) = pd(12,11) + rrt(348) * density(17) 
  pd(12,17) = pd(12,17) + rrt(348) * density(11) 
  pd(16,11) = pd(16,11) + rrt(348) * density(17) 
  pd(16,17) = pd(16,17) + rrt(348) * density(11) 
  pd(17,11) = pd(17,11) - rrt(348) * density(17) 
  pd(17,17) = pd(17,17) - rrt(348) * density(11) 
  pd(12,12) = pd(12,12) - rrt(349) * density(17) 
  pd(12,17) = pd(12,17) - rrt(349) * density(12) 
  pd(13,12) = pd(13,12) + rrt(349) * density(17) 
  pd(13,17) = pd(13,17) + rrt(349) * density(12) 
  pd(16,12) = pd(16,12) + rrt(349) * density(17) 
  pd(16,17) = pd(16,17) + rrt(349) * density(12) 
  pd(17,12) = pd(17,12) - rrt(349) * density(17) 
  pd(17,17) = pd(17,17) - rrt(349) * density(12) 
  pd(13,13) = pd(13,13) - rrt(350) * density(17) 
  pd(13,17) = pd(13,17) - rrt(350) * density(13) 
  pd(14,13) = pd(14,13) + rrt(350) * density(17) 
  pd(14,17) = pd(14,17) + rrt(350) * density(13) 
  pd(16,13) = pd(16,13) + rrt(350) * density(17) 
  pd(16,17) = pd(16,17) + rrt(350) * density(13) 
  pd(17,13) = pd(17,13) - rrt(350) * density(17) 
  pd(17,17) = pd(17,17) - rrt(350) * density(13) 
  pd(14,14) = pd(14,14) - rrt(351) * density(17) 
  pd(14,17) = pd(14,17) - rrt(351) * density(14) 
  pd(15,14) = pd(15,14) + rrt(351) * density(17) 
  pd(15,17) = pd(15,17) + rrt(351) * density(14) 
  pd(16,14) = pd(16,14) + rrt(351) * density(17) 
  pd(16,17) = pd(16,17) + rrt(351) * density(14) 
  pd(17,14) = pd(17,14) - rrt(351) * density(17) 
  pd(17,17) = pd(17,17) - rrt(351) * density(14) 
  pd(15,15) = pd(15,15) - rrt(352) * density(17) 
  pd(15,17) = pd(15,17) - rrt(352) * density(15) 
  pd(16,15) = pd(16,15) + rrt(352) * density(17) * 2.0d0
  pd(16,17) = pd(16,17) + rrt(352) * density(15) * 2.0d0
  pd(17,15) = pd(17,15) - rrt(352) * density(17) 
  pd(17,17) = pd(17,17) - rrt(352) * density(15) 
  pd(03,07) = pd(03,07) + rrt(353) * density(07) * 2.0d0
  pd(07,07) = pd(07,07) - rrt(353) * density(07) * 4.0d0
  pd(08,07) = pd(08,07) + rrt(353) * density(07) * 2.0d0
  pd(03,07) = pd(03,07) + rrt(354) * density(08) 
  pd(03,08) = pd(03,08) + rrt(354) * density(07) 
  pd(07,07) = pd(07,07) - rrt(354) * density(08) 
  pd(07,08) = pd(07,08) - rrt(354) * density(07) 
  pd(08,07) = pd(08,07) - rrt(354) * density(08) 
  pd(08,08) = pd(08,08) - rrt(354) * density(07) 
  pd(09,07) = pd(09,07) + rrt(354) * density(08) 
  pd(09,08) = pd(09,08) + rrt(354) * density(07) 
  pd(03,03) = pd(03,03) - rrt(355) * density(08) 
  pd(03,08) = pd(03,08) - rrt(355) * density(03) 
  pd(07,03) = pd(07,03) + rrt(355) * density(08) * 2.0d0
  pd(07,08) = pd(07,08) + rrt(355) * density(03) * 2.0d0
  pd(08,03) = pd(08,03) - rrt(355) * density(08) 
  pd(08,08) = pd(08,08) - rrt(355) * density(03) 
  pd(07,08) = pd(07,08) + rrt(356) * density(08) * 2.0d0
  pd(08,08) = pd(08,08) - rrt(356) * density(08) * 4.0d0
  pd(09,08) = pd(09,08) + rrt(356) * density(08) * 2.0d0
  pd(03,03) = pd(03,03) - rrt(357) * density(09) 
  pd(03,09) = pd(03,09) - rrt(357) * density(03) 
  pd(07,03) = pd(07,03) + rrt(357) * density(09) 
  pd(07,09) = pd(07,09) + rrt(357) * density(03) 
  pd(08,03) = pd(08,03) + rrt(357) * density(09) 
  pd(08,09) = pd(08,09) + rrt(357) * density(03) 
  pd(09,03) = pd(09,03) - rrt(357) * density(09) 
  pd(09,09) = pd(09,09) - rrt(357) * density(03) 
  pd(07,07) = pd(07,07) - rrt(358) * density(09) 
  pd(07,09) = pd(07,09) - rrt(358) * density(07) 
  pd(08,07) = pd(08,07) + rrt(358) * density(09) * 2.0d0
  pd(08,09) = pd(08,09) + rrt(358) * density(07) * 2.0d0
  pd(09,07) = pd(09,07) - rrt(358) * density(09) 
  pd(09,09) = pd(09,09) - rrt(358) * density(07) 
  pd(02,02) = pd(02,02) - rrt(359) * density(07) 
  pd(02,07) = pd(02,07) - rrt(359) * density(02) 
  pd(03,02) = pd(03,02) + rrt(359) * density(07) 
  pd(03,07) = pd(03,07) + rrt(359) * density(02) 
  pd(07,02) = pd(07,02) - rrt(359) * density(07) 
  pd(07,07) = pd(07,07) - rrt(359) * density(02) 
  pd(10,02) = pd(10,02) + rrt(359) * density(07) 
  pd(10,07) = pd(10,07) + rrt(359) * density(02) 
  pd(03,07) = pd(03,07) + rrt(360) * density(10) 
  pd(03,10) = pd(03,10) + rrt(360) * density(07) 
  pd(07,07) = pd(07,07) - rrt(360) * density(10) 
  pd(07,10) = pd(07,10) - rrt(360) * density(07) 
  pd(10,07) = pd(10,07) - rrt(360) * density(10) 
  pd(10,10) = pd(10,10) - rrt(360) * density(07) 
  pd(11,07) = pd(11,07) + rrt(360) * density(10) 
  pd(11,10) = pd(11,10) + rrt(360) * density(07) 
  pd(03,07) = pd(03,07) + rrt(361) * density(11) 
  pd(03,11) = pd(03,11) + rrt(361) * density(07) 
  pd(07,07) = pd(07,07) - rrt(361) * density(11) 
  pd(07,11) = pd(07,11) - rrt(361) * density(07) 
  pd(11,07) = pd(11,07) - rrt(361) * density(11) 
  pd(11,11) = pd(11,11) - rrt(361) * density(07) 
  pd(12,07) = pd(12,07) + rrt(361) * density(11) 
  pd(12,11) = pd(12,11) + rrt(361) * density(07) 
  pd(03,07) = pd(03,07) + rrt(362) * density(12) 
  pd(03,12) = pd(03,12) + rrt(362) * density(07) 
  pd(07,07) = pd(07,07) - rrt(362) * density(12) 
  pd(07,12) = pd(07,12) - rrt(362) * density(07) 
  pd(12,07) = pd(12,07) - rrt(362) * density(12) 
  pd(12,12) = pd(12,12) - rrt(362) * density(07) 
  pd(13,07) = pd(13,07) + rrt(362) * density(12) 
  pd(13,12) = pd(13,12) + rrt(362) * density(07) 
  pd(03,07) = pd(03,07) + rrt(363) * density(13) 
  pd(03,13) = pd(03,13) + rrt(363) * density(07) 
  pd(07,07) = pd(07,07) - rrt(363) * density(13) 
  pd(07,13) = pd(07,13) - rrt(363) * density(07) 
  pd(13,07) = pd(13,07) - rrt(363) * density(13) 
  pd(13,13) = pd(13,13) - rrt(363) * density(07) 
  pd(14,07) = pd(14,07) + rrt(363) * density(13) 
  pd(14,13) = pd(14,13) + rrt(363) * density(07) 
  pd(03,07) = pd(03,07) + rrt(364) * density(14) 
  pd(03,14) = pd(03,14) + rrt(364) * density(07) 
  pd(07,07) = pd(07,07) - rrt(364) * density(14) 
  pd(07,14) = pd(07,14) - rrt(364) * density(07) 
  pd(14,07) = pd(14,07) - rrt(364) * density(14) 
  pd(14,14) = pd(14,14) - rrt(364) * density(07) 
  pd(15,07) = pd(15,07) + rrt(364) * density(14) 
  pd(15,14) = pd(15,14) + rrt(364) * density(07) 
  pd(03,07) = pd(03,07) + rrt(365) * density(15) 
  pd(03,15) = pd(03,15) + rrt(365) * density(07) 
  pd(07,07) = pd(07,07) - rrt(365) * density(15) 
  pd(07,15) = pd(07,15) - rrt(365) * density(07) 
  pd(15,07) = pd(15,07) - rrt(365) * density(15) 
  pd(15,15) = pd(15,15) - rrt(365) * density(07) 
  pd(16,07) = pd(16,07) + rrt(365) * density(15) 
  pd(16,15) = pd(16,15) + rrt(365) * density(07) 
  pd(03,07) = pd(03,07) + rrt(366) * density(16) 
  pd(03,16) = pd(03,16) + rrt(366) * density(07) 
  pd(07,07) = pd(07,07) - rrt(366) * density(16) 
  pd(07,16) = pd(07,16) - rrt(366) * density(07) 
  pd(16,07) = pd(16,07) - rrt(366) * density(16) 
  pd(16,16) = pd(16,16) - rrt(366) * density(07) 
  pd(17,07) = pd(17,07) + rrt(366) * density(16) 
  pd(17,16) = pd(17,16) + rrt(366) * density(07) 
  pd(02,02) = pd(02,02) - rrt(367) * density(08) 
  pd(02,08) = pd(02,08) - rrt(367) * density(02) 
  pd(07,02) = pd(07,02) + rrt(367) * density(08) 
  pd(07,08) = pd(07,08) + rrt(367) * density(02) 
  pd(08,02) = pd(08,02) - rrt(367) * density(08) 
  pd(08,08) = pd(08,08) - rrt(367) * density(02) 
  pd(10,02) = pd(10,02) + rrt(367) * density(08) 
  pd(10,08) = pd(10,08) + rrt(367) * density(02) 
  pd(07,08) = pd(07,08) + rrt(368) * density(10) 
  pd(07,10) = pd(07,10) + rrt(368) * density(08) 
  pd(08,08) = pd(08,08) - rrt(368) * density(10) 
  pd(08,10) = pd(08,10) - rrt(368) * density(08) 
  pd(10,08) = pd(10,08) - rrt(368) * density(10) 
  pd(10,10) = pd(10,10) - rrt(368) * density(08) 
  pd(11,08) = pd(11,08) + rrt(368) * density(10) 
  pd(11,10) = pd(11,10) + rrt(368) * density(08) 
  pd(07,08) = pd(07,08) + rrt(369) * density(11) 
  pd(07,11) = pd(07,11) + rrt(369) * density(08) 
  pd(08,08) = pd(08,08) - rrt(369) * density(11) 
  pd(08,11) = pd(08,11) - rrt(369) * density(08) 
  pd(11,08) = pd(11,08) - rrt(369) * density(11) 
  pd(11,11) = pd(11,11) - rrt(369) * density(08) 
  pd(12,08) = pd(12,08) + rrt(369) * density(11) 
  pd(12,11) = pd(12,11) + rrt(369) * density(08) 
  pd(07,08) = pd(07,08) + rrt(370) * density(12) 
  pd(07,12) = pd(07,12) + rrt(370) * density(08) 
  pd(08,08) = pd(08,08) - rrt(370) * density(12) 
  pd(08,12) = pd(08,12) - rrt(370) * density(08) 
  pd(12,08) = pd(12,08) - rrt(370) * density(12) 
  pd(12,12) = pd(12,12) - rrt(370) * density(08) 
  pd(13,08) = pd(13,08) + rrt(370) * density(12) 
  pd(13,12) = pd(13,12) + rrt(370) * density(08) 
  pd(07,08) = pd(07,08) + rrt(371) * density(13) 
  pd(07,13) = pd(07,13) + rrt(371) * density(08) 
  pd(08,08) = pd(08,08) - rrt(371) * density(13) 
  pd(08,13) = pd(08,13) - rrt(371) * density(08) 
  pd(13,08) = pd(13,08) - rrt(371) * density(13) 
  pd(13,13) = pd(13,13) - rrt(371) * density(08) 
  pd(14,08) = pd(14,08) + rrt(371) * density(13) 
  pd(14,13) = pd(14,13) + rrt(371) * density(08) 
  pd(07,08) = pd(07,08) + rrt(372) * density(14) 
  pd(07,14) = pd(07,14) + rrt(372) * density(08) 
  pd(08,08) = pd(08,08) - rrt(372) * density(14) 
  pd(08,14) = pd(08,14) - rrt(372) * density(08) 
  pd(14,08) = pd(14,08) - rrt(372) * density(14) 
  pd(14,14) = pd(14,14) - rrt(372) * density(08) 
  pd(15,08) = pd(15,08) + rrt(372) * density(14) 
  pd(15,14) = pd(15,14) + rrt(372) * density(08) 
  pd(07,08) = pd(07,08) + rrt(373) * density(15) 
  pd(07,15) = pd(07,15) + rrt(373) * density(08) 
  pd(08,08) = pd(08,08) - rrt(373) * density(15) 
  pd(08,15) = pd(08,15) - rrt(373) * density(08) 
  pd(15,08) = pd(15,08) - rrt(373) * density(15) 
  pd(15,15) = pd(15,15) - rrt(373) * density(08) 
  pd(16,08) = pd(16,08) + rrt(373) * density(15) 
  pd(16,15) = pd(16,15) + rrt(373) * density(08) 
  pd(07,08) = pd(07,08) + rrt(374) * density(16) 
  pd(07,16) = pd(07,16) + rrt(374) * density(08) 
  pd(08,08) = pd(08,08) - rrt(374) * density(16) 
  pd(08,16) = pd(08,16) - rrt(374) * density(08) 
  pd(16,08) = pd(16,08) - rrt(374) * density(16) 
  pd(16,16) = pd(16,16) - rrt(374) * density(08) 
  pd(17,08) = pd(17,08) + rrt(374) * density(16) 
  pd(17,16) = pd(17,16) + rrt(374) * density(08) 
  pd(02,02) = pd(02,02) - rrt(375) * density(09) 
  pd(02,09) = pd(02,09) - rrt(375) * density(02) 
  pd(08,02) = pd(08,02) + rrt(375) * density(09) 
  pd(08,09) = pd(08,09) + rrt(375) * density(02) 
  pd(09,02) = pd(09,02) - rrt(375) * density(09) 
  pd(09,09) = pd(09,09) - rrt(375) * density(02) 
  pd(10,02) = pd(10,02) + rrt(375) * density(09) 
  pd(10,09) = pd(10,09) + rrt(375) * density(02) 
  pd(08,09) = pd(08,09) + rrt(376) * density(10) 
  pd(08,10) = pd(08,10) + rrt(376) * density(09) 
  pd(09,09) = pd(09,09) - rrt(376) * density(10) 
  pd(09,10) = pd(09,10) - rrt(376) * density(09) 
  pd(10,09) = pd(10,09) - rrt(376) * density(10) 
  pd(10,10) = pd(10,10) - rrt(376) * density(09) 
  pd(11,09) = pd(11,09) + rrt(376) * density(10) 
  pd(11,10) = pd(11,10) + rrt(376) * density(09) 
  pd(08,09) = pd(08,09) + rrt(377) * density(11) 
  pd(08,11) = pd(08,11) + rrt(377) * density(09) 
  pd(09,09) = pd(09,09) - rrt(377) * density(11) 
  pd(09,11) = pd(09,11) - rrt(377) * density(09) 
  pd(11,09) = pd(11,09) - rrt(377) * density(11) 
  pd(11,11) = pd(11,11) - rrt(377) * density(09) 
  pd(12,09) = pd(12,09) + rrt(377) * density(11) 
  pd(12,11) = pd(12,11) + rrt(377) * density(09) 
  pd(08,09) = pd(08,09) + rrt(378) * density(12) 
  pd(08,12) = pd(08,12) + rrt(378) * density(09) 
  pd(09,09) = pd(09,09) - rrt(378) * density(12) 
  pd(09,12) = pd(09,12) - rrt(378) * density(09) 
  pd(12,09) = pd(12,09) - rrt(378) * density(12) 
  pd(12,12) = pd(12,12) - rrt(378) * density(09) 
  pd(13,09) = pd(13,09) + rrt(378) * density(12) 
  pd(13,12) = pd(13,12) + rrt(378) * density(09) 
  pd(08,09) = pd(08,09) + rrt(379) * density(13) 
  pd(08,13) = pd(08,13) + rrt(379) * density(09) 
  pd(09,09) = pd(09,09) - rrt(379) * density(13) 
  pd(09,13) = pd(09,13) - rrt(379) * density(09) 
  pd(13,09) = pd(13,09) - rrt(379) * density(13) 
  pd(13,13) = pd(13,13) - rrt(379) * density(09) 
  pd(14,09) = pd(14,09) + rrt(379) * density(13) 
  pd(14,13) = pd(14,13) + rrt(379) * density(09) 
  pd(08,09) = pd(08,09) + rrt(380) * density(14) 
  pd(08,14) = pd(08,14) + rrt(380) * density(09) 
  pd(09,09) = pd(09,09) - rrt(380) * density(14) 
  pd(09,14) = pd(09,14) - rrt(380) * density(09) 
  pd(14,09) = pd(14,09) - rrt(380) * density(14) 
  pd(14,14) = pd(14,14) - rrt(380) * density(09) 
  pd(15,09) = pd(15,09) + rrt(380) * density(14) 
  pd(15,14) = pd(15,14) + rrt(380) * density(09) 
  pd(08,09) = pd(08,09) + rrt(381) * density(15) 
  pd(08,15) = pd(08,15) + rrt(381) * density(09) 
  pd(09,09) = pd(09,09) - rrt(381) * density(15) 
  pd(09,15) = pd(09,15) - rrt(381) * density(09) 
  pd(15,09) = pd(15,09) - rrt(381) * density(15) 
  pd(15,15) = pd(15,15) - rrt(381) * density(09) 
  pd(16,09) = pd(16,09) + rrt(381) * density(15) 
  pd(16,15) = pd(16,15) + rrt(381) * density(09) 
  pd(08,09) = pd(08,09) + rrt(382) * density(16) 
  pd(08,16) = pd(08,16) + rrt(382) * density(09) 
  pd(09,09) = pd(09,09) - rrt(382) * density(16) 
  pd(09,16) = pd(09,16) - rrt(382) * density(09) 
  pd(16,09) = pd(16,09) - rrt(382) * density(16) 
  pd(16,16) = pd(16,16) - rrt(382) * density(09) 
  pd(17,09) = pd(17,09) + rrt(382) * density(16) 
  pd(17,16) = pd(17,16) + rrt(382) * density(09) 
  pd(02,03) = pd(02,03) + rrt(383) * density(10) 
  pd(02,10) = pd(02,10) + rrt(383) * density(03) 
  pd(03,03) = pd(03,03) - rrt(383) * density(10) 
  pd(03,10) = pd(03,10) - rrt(383) * density(03) 
  pd(07,03) = pd(07,03) + rrt(383) * density(10) 
  pd(07,10) = pd(07,10) + rrt(383) * density(03) 
  pd(10,03) = pd(10,03) - rrt(383) * density(10) 
  pd(10,10) = pd(10,10) - rrt(383) * density(03) 
  pd(03,03) = pd(03,03) - rrt(384) * density(11) 
  pd(03,11) = pd(03,11) - rrt(384) * density(03) 
  pd(07,03) = pd(07,03) + rrt(384) * density(11) 
  pd(07,11) = pd(07,11) + rrt(384) * density(03) 
  pd(10,03) = pd(10,03) + rrt(384) * density(11) 
  pd(10,11) = pd(10,11) + rrt(384) * density(03) 
  pd(11,03) = pd(11,03) - rrt(384) * density(11) 
  pd(11,11) = pd(11,11) - rrt(384) * density(03) 
  pd(03,03) = pd(03,03) - rrt(385) * density(12) 
  pd(03,12) = pd(03,12) - rrt(385) * density(03) 
  pd(07,03) = pd(07,03) + rrt(385) * density(12) 
  pd(07,12) = pd(07,12) + rrt(385) * density(03) 
  pd(11,03) = pd(11,03) + rrt(385) * density(12) 
  pd(11,12) = pd(11,12) + rrt(385) * density(03) 
  pd(12,03) = pd(12,03) - rrt(385) * density(12) 
  pd(12,12) = pd(12,12) - rrt(385) * density(03) 
  pd(03,03) = pd(03,03) - rrt(386) * density(13) 
  pd(03,13) = pd(03,13) - rrt(386) * density(03) 
  pd(07,03) = pd(07,03) + rrt(386) * density(13) 
  pd(07,13) = pd(07,13) + rrt(386) * density(03) 
  pd(12,03) = pd(12,03) + rrt(386) * density(13) 
  pd(12,13) = pd(12,13) + rrt(386) * density(03) 
  pd(13,03) = pd(13,03) - rrt(386) * density(13) 
  pd(13,13) = pd(13,13) - rrt(386) * density(03) 
  pd(03,03) = pd(03,03) - rrt(387) * density(14) 
  pd(03,14) = pd(03,14) - rrt(387) * density(03) 
  pd(07,03) = pd(07,03) + rrt(387) * density(14) 
  pd(07,14) = pd(07,14) + rrt(387) * density(03) 
  pd(13,03) = pd(13,03) + rrt(387) * density(14) 
  pd(13,14) = pd(13,14) + rrt(387) * density(03) 
  pd(14,03) = pd(14,03) - rrt(387) * density(14) 
  pd(14,14) = pd(14,14) - rrt(387) * density(03) 
  pd(03,03) = pd(03,03) - rrt(388) * density(15) 
  pd(03,15) = pd(03,15) - rrt(388) * density(03) 
  pd(07,03) = pd(07,03) + rrt(388) * density(15) 
  pd(07,15) = pd(07,15) + rrt(388) * density(03) 
  pd(14,03) = pd(14,03) + rrt(388) * density(15) 
  pd(14,15) = pd(14,15) + rrt(388) * density(03) 
  pd(15,03) = pd(15,03) - rrt(388) * density(15) 
  pd(15,15) = pd(15,15) - rrt(388) * density(03) 
  pd(03,03) = pd(03,03) - rrt(389) * density(16) 
  pd(03,16) = pd(03,16) - rrt(389) * density(03) 
  pd(07,03) = pd(07,03) + rrt(389) * density(16) 
  pd(07,16) = pd(07,16) + rrt(389) * density(03) 
  pd(15,03) = pd(15,03) + rrt(389) * density(16) 
  pd(15,16) = pd(15,16) + rrt(389) * density(03) 
  pd(16,03) = pd(16,03) - rrt(389) * density(16) 
  pd(16,16) = pd(16,16) - rrt(389) * density(03) 
  pd(03,03) = pd(03,03) - rrt(390) * density(17) 
  pd(03,17) = pd(03,17) - rrt(390) * density(03) 
  pd(07,03) = pd(07,03) + rrt(390) * density(17) 
  pd(07,17) = pd(07,17) + rrt(390) * density(03) 
  pd(16,03) = pd(16,03) + rrt(390) * density(17) 
  pd(16,17) = pd(16,17) + rrt(390) * density(03) 
  pd(17,03) = pd(17,03) - rrt(390) * density(17) 
  pd(17,17) = pd(17,17) - rrt(390) * density(03) 
  pd(02,07) = pd(02,07) + rrt(391) * density(10) 
  pd(02,10) = pd(02,10) + rrt(391) * density(07) 
  pd(07,07) = pd(07,07) - rrt(391) * density(10) 
  pd(07,10) = pd(07,10) - rrt(391) * density(07) 
  pd(08,07) = pd(08,07) + rrt(391) * density(10) 
  pd(08,10) = pd(08,10) + rrt(391) * density(07) 
  pd(10,07) = pd(10,07) - rrt(391) * density(10) 
  pd(10,10) = pd(10,10) - rrt(391) * density(07) 
  pd(07,07) = pd(07,07) - rrt(392) * density(11) 
  pd(07,11) = pd(07,11) - rrt(392) * density(07) 
  pd(08,07) = pd(08,07) + rrt(392) * density(11) 
  pd(08,11) = pd(08,11) + rrt(392) * density(07) 
  pd(10,07) = pd(10,07) + rrt(392) * density(11) 
  pd(10,11) = pd(10,11) + rrt(392) * density(07) 
  pd(11,07) = pd(11,07) - rrt(392) * density(11) 
  pd(11,11) = pd(11,11) - rrt(392) * density(07) 
  pd(07,07) = pd(07,07) - rrt(393) * density(12) 
  pd(07,12) = pd(07,12) - rrt(393) * density(07) 
  pd(08,07) = pd(08,07) + rrt(393) * density(12) 
  pd(08,12) = pd(08,12) + rrt(393) * density(07) 
  pd(11,07) = pd(11,07) + rrt(393) * density(12) 
  pd(11,12) = pd(11,12) + rrt(393) * density(07) 
  pd(12,07) = pd(12,07) - rrt(393) * density(12) 
  pd(12,12) = pd(12,12) - rrt(393) * density(07) 
  pd(07,07) = pd(07,07) - rrt(394) * density(13) 
  pd(07,13) = pd(07,13) - rrt(394) * density(07) 
  pd(08,07) = pd(08,07) + rrt(394) * density(13) 
  pd(08,13) = pd(08,13) + rrt(394) * density(07) 
  pd(12,07) = pd(12,07) + rrt(394) * density(13) 
  pd(12,13) = pd(12,13) + rrt(394) * density(07) 
  pd(13,07) = pd(13,07) - rrt(394) * density(13) 
  pd(13,13) = pd(13,13) - rrt(394) * density(07) 
  pd(07,07) = pd(07,07) - rrt(395) * density(14) 
  pd(07,14) = pd(07,14) - rrt(395) * density(07) 
  pd(08,07) = pd(08,07) + rrt(395) * density(14) 
  pd(08,14) = pd(08,14) + rrt(395) * density(07) 
  pd(13,07) = pd(13,07) + rrt(395) * density(14) 
  pd(13,14) = pd(13,14) + rrt(395) * density(07) 
  pd(14,07) = pd(14,07) - rrt(395) * density(14) 
  pd(14,14) = pd(14,14) - rrt(395) * density(07) 
  pd(07,07) = pd(07,07) - rrt(396) * density(15) 
  pd(07,15) = pd(07,15) - rrt(396) * density(07) 
  pd(08,07) = pd(08,07) + rrt(396) * density(15) 
  pd(08,15) = pd(08,15) + rrt(396) * density(07) 
  pd(14,07) = pd(14,07) + rrt(396) * density(15) 
  pd(14,15) = pd(14,15) + rrt(396) * density(07) 
  pd(15,07) = pd(15,07) - rrt(396) * density(15) 
  pd(15,15) = pd(15,15) - rrt(396) * density(07) 
  pd(07,07) = pd(07,07) - rrt(397) * density(16) 
  pd(07,16) = pd(07,16) - rrt(397) * density(07) 
  pd(08,07) = pd(08,07) + rrt(397) * density(16) 
  pd(08,16) = pd(08,16) + rrt(397) * density(07) 
  pd(15,07) = pd(15,07) + rrt(397) * density(16) 
  pd(15,16) = pd(15,16) + rrt(397) * density(07) 
  pd(16,07) = pd(16,07) - rrt(397) * density(16) 
  pd(16,16) = pd(16,16) - rrt(397) * density(07) 
  pd(07,07) = pd(07,07) - rrt(398) * density(17) 
  pd(07,17) = pd(07,17) - rrt(398) * density(07) 
  pd(08,07) = pd(08,07) + rrt(398) * density(17) 
  pd(08,17) = pd(08,17) + rrt(398) * density(07) 
  pd(16,07) = pd(16,07) + rrt(398) * density(17) 
  pd(16,17) = pd(16,17) + rrt(398) * density(07) 
  pd(17,07) = pd(17,07) - rrt(398) * density(17) 
  pd(17,17) = pd(17,17) - rrt(398) * density(07) 
  pd(02,08) = pd(02,08) + rrt(399) * density(10) 
  pd(02,10) = pd(02,10) + rrt(399) * density(08) 
  pd(08,08) = pd(08,08) - rrt(399) * density(10) 
  pd(08,10) = pd(08,10) - rrt(399) * density(08) 
  pd(09,08) = pd(09,08) + rrt(399) * density(10) 
  pd(09,10) = pd(09,10) + rrt(399) * density(08) 
  pd(10,08) = pd(10,08) - rrt(399) * density(10) 
  pd(10,10) = pd(10,10) - rrt(399) * density(08) 
  pd(08,08) = pd(08,08) - rrt(400) * density(11) 
  pd(08,11) = pd(08,11) - rrt(400) * density(08) 
  pd(09,08) = pd(09,08) + rrt(400) * density(11) 
  pd(09,11) = pd(09,11) + rrt(400) * density(08) 
  pd(10,08) = pd(10,08) + rrt(400) * density(11) 
  pd(10,11) = pd(10,11) + rrt(400) * density(08) 
  pd(11,08) = pd(11,08) - rrt(400) * density(11) 
  pd(11,11) = pd(11,11) - rrt(400) * density(08) 
  pd(08,08) = pd(08,08) - rrt(401) * density(12) 
  pd(08,12) = pd(08,12) - rrt(401) * density(08) 
  pd(09,08) = pd(09,08) + rrt(401) * density(12) 
  pd(09,12) = pd(09,12) + rrt(401) * density(08) 
  pd(11,08) = pd(11,08) + rrt(401) * density(12) 
  pd(11,12) = pd(11,12) + rrt(401) * density(08) 
  pd(12,08) = pd(12,08) - rrt(401) * density(12) 
  pd(12,12) = pd(12,12) - rrt(401) * density(08) 
  pd(08,08) = pd(08,08) - rrt(402) * density(13) 
  pd(08,13) = pd(08,13) - rrt(402) * density(08) 
  pd(09,08) = pd(09,08) + rrt(402) * density(13) 
  pd(09,13) = pd(09,13) + rrt(402) * density(08) 
  pd(12,08) = pd(12,08) + rrt(402) * density(13) 
  pd(12,13) = pd(12,13) + rrt(402) * density(08) 
  pd(13,08) = pd(13,08) - rrt(402) * density(13) 
  pd(13,13) = pd(13,13) - rrt(402) * density(08) 
  pd(08,08) = pd(08,08) - rrt(403) * density(14) 
  pd(08,14) = pd(08,14) - rrt(403) * density(08) 
  pd(09,08) = pd(09,08) + rrt(403) * density(14) 
  pd(09,14) = pd(09,14) + rrt(403) * density(08) 
  pd(13,08) = pd(13,08) + rrt(403) * density(14) 
  pd(13,14) = pd(13,14) + rrt(403) * density(08) 
  pd(14,08) = pd(14,08) - rrt(403) * density(14) 
  pd(14,14) = pd(14,14) - rrt(403) * density(08) 
  pd(08,08) = pd(08,08) - rrt(404) * density(15) 
  pd(08,15) = pd(08,15) - rrt(404) * density(08) 
  pd(09,08) = pd(09,08) + rrt(404) * density(15) 
  pd(09,15) = pd(09,15) + rrt(404) * density(08) 
  pd(14,08) = pd(14,08) + rrt(404) * density(15) 
  pd(14,15) = pd(14,15) + rrt(404) * density(08) 
  pd(15,08) = pd(15,08) - rrt(404) * density(15) 
  pd(15,15) = pd(15,15) - rrt(404) * density(08) 
  pd(08,08) = pd(08,08) - rrt(405) * density(16) 
  pd(08,16) = pd(08,16) - rrt(405) * density(08) 
  pd(09,08) = pd(09,08) + rrt(405) * density(16) 
  pd(09,16) = pd(09,16) + rrt(405) * density(08) 
  pd(15,08) = pd(15,08) + rrt(405) * density(16) 
  pd(15,16) = pd(15,16) + rrt(405) * density(08) 
  pd(16,08) = pd(16,08) - rrt(405) * density(16) 
  pd(16,16) = pd(16,16) - rrt(405) * density(08) 
  pd(08,08) = pd(08,08) - rrt(406) * density(17) 
  pd(08,17) = pd(08,17) - rrt(406) * density(08) 
  pd(09,08) = pd(09,08) + rrt(406) * density(17) 
  pd(09,17) = pd(09,17) + rrt(406) * density(08) 
  pd(16,08) = pd(16,08) + rrt(406) * density(17) 
  pd(16,17) = pd(16,17) + rrt(406) * density(08) 
  pd(17,08) = pd(17,08) - rrt(406) * density(17) 
  pd(17,17) = pd(17,17) - rrt(406) * density(08) 
  pd(02,02) = pd(02,02) - rrt(407) * density(07) 
  pd(02,07) = pd(02,07) - rrt(407) * density(02) 
  pd(03,02) = pd(03,02) + rrt(407) * density(07) 
  pd(03,07) = pd(03,07) + rrt(407) * density(02) 
  pd(07,02) = pd(07,02) - rrt(407) * density(07) 
  pd(07,07) = pd(07,07) - rrt(407) * density(02) 
  pd(11,02) = pd(11,02) + rrt(407) * density(07) 
  pd(11,07) = pd(11,07) + rrt(407) * density(02) 
  pd(03,07) = pd(03,07) + rrt(408) * density(10) 
  pd(03,10) = pd(03,10) + rrt(408) * density(07) 
  pd(07,07) = pd(07,07) - rrt(408) * density(10) 
  pd(07,10) = pd(07,10) - rrt(408) * density(07) 
  pd(10,07) = pd(10,07) - rrt(408) * density(10) 
  pd(10,10) = pd(10,10) - rrt(408) * density(07) 
  pd(12,07) = pd(12,07) + rrt(408) * density(10) 
  pd(12,10) = pd(12,10) + rrt(408) * density(07) 
  pd(03,07) = pd(03,07) + rrt(409) * density(11) 
  pd(03,11) = pd(03,11) + rrt(409) * density(07) 
  pd(07,07) = pd(07,07) - rrt(409) * density(11) 
  pd(07,11) = pd(07,11) - rrt(409) * density(07) 
  pd(11,07) = pd(11,07) - rrt(409) * density(11) 
  pd(11,11) = pd(11,11) - rrt(409) * density(07) 
  pd(13,07) = pd(13,07) + rrt(409) * density(11) 
  pd(13,11) = pd(13,11) + rrt(409) * density(07) 
  pd(03,07) = pd(03,07) + rrt(410) * density(12) 
  pd(03,12) = pd(03,12) + rrt(410) * density(07) 
  pd(07,07) = pd(07,07) - rrt(410) * density(12) 
  pd(07,12) = pd(07,12) - rrt(410) * density(07) 
  pd(12,07) = pd(12,07) - rrt(410) * density(12) 
  pd(12,12) = pd(12,12) - rrt(410) * density(07) 
  pd(14,07) = pd(14,07) + rrt(410) * density(12) 
  pd(14,12) = pd(14,12) + rrt(410) * density(07) 
  pd(03,07) = pd(03,07) + rrt(411) * density(13) 
  pd(03,13) = pd(03,13) + rrt(411) * density(07) 
  pd(07,07) = pd(07,07) - rrt(411) * density(13) 
  pd(07,13) = pd(07,13) - rrt(411) * density(07) 
  pd(13,07) = pd(13,07) - rrt(411) * density(13) 
  pd(13,13) = pd(13,13) - rrt(411) * density(07) 
  pd(15,07) = pd(15,07) + rrt(411) * density(13) 
  pd(15,13) = pd(15,13) + rrt(411) * density(07) 
  pd(03,07) = pd(03,07) + rrt(412) * density(14) 
  pd(03,14) = pd(03,14) + rrt(412) * density(07) 
  pd(07,07) = pd(07,07) - rrt(412) * density(14) 
  pd(07,14) = pd(07,14) - rrt(412) * density(07) 
  pd(14,07) = pd(14,07) - rrt(412) * density(14) 
  pd(14,14) = pd(14,14) - rrt(412) * density(07) 
  pd(16,07) = pd(16,07) + rrt(412) * density(14) 
  pd(16,14) = pd(16,14) + rrt(412) * density(07) 
  pd(03,07) = pd(03,07) + rrt(413) * density(15) 
  pd(03,15) = pd(03,15) + rrt(413) * density(07) 
  pd(07,07) = pd(07,07) - rrt(413) * density(15) 
  pd(07,15) = pd(07,15) - rrt(413) * density(07) 
  pd(15,07) = pd(15,07) - rrt(413) * density(15) 
  pd(15,15) = pd(15,15) - rrt(413) * density(07) 
  pd(17,07) = pd(17,07) + rrt(413) * density(15) 
  pd(17,15) = pd(17,15) + rrt(413) * density(07) 
  pd(02,02) = pd(02,02) - rrt(414) * density(08) 
  pd(02,08) = pd(02,08) - rrt(414) * density(02) 
  pd(07,02) = pd(07,02) + rrt(414) * density(08) 
  pd(07,08) = pd(07,08) + rrt(414) * density(02) 
  pd(08,02) = pd(08,02) - rrt(414) * density(08) 
  pd(08,08) = pd(08,08) - rrt(414) * density(02) 
  pd(11,02) = pd(11,02) + rrt(414) * density(08) 
  pd(11,08) = pd(11,08) + rrt(414) * density(02) 
  pd(07,08) = pd(07,08) + rrt(415) * density(10) 
  pd(07,10) = pd(07,10) + rrt(415) * density(08) 
  pd(08,08) = pd(08,08) - rrt(415) * density(10) 
  pd(08,10) = pd(08,10) - rrt(415) * density(08) 
  pd(10,08) = pd(10,08) - rrt(415) * density(10) 
  pd(10,10) = pd(10,10) - rrt(415) * density(08) 
  pd(12,08) = pd(12,08) + rrt(415) * density(10) 
  pd(12,10) = pd(12,10) + rrt(415) * density(08) 
  pd(07,08) = pd(07,08) + rrt(416) * density(11) 
  pd(07,11) = pd(07,11) + rrt(416) * density(08) 
  pd(08,08) = pd(08,08) - rrt(416) * density(11) 
  pd(08,11) = pd(08,11) - rrt(416) * density(08) 
  pd(11,08) = pd(11,08) - rrt(416) * density(11) 
  pd(11,11) = pd(11,11) - rrt(416) * density(08) 
  pd(13,08) = pd(13,08) + rrt(416) * density(11) 
  pd(13,11) = pd(13,11) + rrt(416) * density(08) 
  pd(07,08) = pd(07,08) + rrt(417) * density(12) 
  pd(07,12) = pd(07,12) + rrt(417) * density(08) 
  pd(08,08) = pd(08,08) - rrt(417) * density(12) 
  pd(08,12) = pd(08,12) - rrt(417) * density(08) 
  pd(12,08) = pd(12,08) - rrt(417) * density(12) 
  pd(12,12) = pd(12,12) - rrt(417) * density(08) 
  pd(14,08) = pd(14,08) + rrt(417) * density(12) 
  pd(14,12) = pd(14,12) + rrt(417) * density(08) 
  pd(07,08) = pd(07,08) + rrt(418) * density(13) 
  pd(07,13) = pd(07,13) + rrt(418) * density(08) 
  pd(08,08) = pd(08,08) - rrt(418) * density(13) 
  pd(08,13) = pd(08,13) - rrt(418) * density(08) 
  pd(13,08) = pd(13,08) - rrt(418) * density(13) 
  pd(13,13) = pd(13,13) - rrt(418) * density(08) 
  pd(15,08) = pd(15,08) + rrt(418) * density(13) 
  pd(15,13) = pd(15,13) + rrt(418) * density(08) 
  pd(07,08) = pd(07,08) + rrt(419) * density(14) 
  pd(07,14) = pd(07,14) + rrt(419) * density(08) 
  pd(08,08) = pd(08,08) - rrt(419) * density(14) 
  pd(08,14) = pd(08,14) - rrt(419) * density(08) 
  pd(14,08) = pd(14,08) - rrt(419) * density(14) 
  pd(14,14) = pd(14,14) - rrt(419) * density(08) 
  pd(16,08) = pd(16,08) + rrt(419) * density(14) 
  pd(16,14) = pd(16,14) + rrt(419) * density(08) 
  pd(07,08) = pd(07,08) + rrt(420) * density(15) 
  pd(07,15) = pd(07,15) + rrt(420) * density(08) 
  pd(08,08) = pd(08,08) - rrt(420) * density(15) 
  pd(08,15) = pd(08,15) - rrt(420) * density(08) 
  pd(15,08) = pd(15,08) - rrt(420) * density(15) 
  pd(15,15) = pd(15,15) - rrt(420) * density(08) 
  pd(17,08) = pd(17,08) + rrt(420) * density(15) 
  pd(17,15) = pd(17,15) + rrt(420) * density(08) 
  pd(02,02) = pd(02,02) - rrt(421) * density(09) 
  pd(02,09) = pd(02,09) - rrt(421) * density(02) 
  pd(08,02) = pd(08,02) + rrt(421) * density(09) 
  pd(08,09) = pd(08,09) + rrt(421) * density(02) 
  pd(09,02) = pd(09,02) - rrt(421) * density(09) 
  pd(09,09) = pd(09,09) - rrt(421) * density(02) 
  pd(11,02) = pd(11,02) + rrt(421) * density(09) 
  pd(11,09) = pd(11,09) + rrt(421) * density(02) 
  pd(08,09) = pd(08,09) + rrt(422) * density(10) 
  pd(08,10) = pd(08,10) + rrt(422) * density(09) 
  pd(09,09) = pd(09,09) - rrt(422) * density(10) 
  pd(09,10) = pd(09,10) - rrt(422) * density(09) 
  pd(10,09) = pd(10,09) - rrt(422) * density(10) 
  pd(10,10) = pd(10,10) - rrt(422) * density(09) 
  pd(12,09) = pd(12,09) + rrt(422) * density(10) 
  pd(12,10) = pd(12,10) + rrt(422) * density(09) 
  pd(08,09) = pd(08,09) + rrt(423) * density(11) 
  pd(08,11) = pd(08,11) + rrt(423) * density(09) 
  pd(09,09) = pd(09,09) - rrt(423) * density(11) 
  pd(09,11) = pd(09,11) - rrt(423) * density(09) 
  pd(11,09) = pd(11,09) - rrt(423) * density(11) 
  pd(11,11) = pd(11,11) - rrt(423) * density(09) 
  pd(13,09) = pd(13,09) + rrt(423) * density(11) 
  pd(13,11) = pd(13,11) + rrt(423) * density(09) 
  pd(08,09) = pd(08,09) + rrt(424) * density(12) 
  pd(08,12) = pd(08,12) + rrt(424) * density(09) 
  pd(09,09) = pd(09,09) - rrt(424) * density(12) 
  pd(09,12) = pd(09,12) - rrt(424) * density(09) 
  pd(12,09) = pd(12,09) - rrt(424) * density(12) 
  pd(12,12) = pd(12,12) - rrt(424) * density(09) 
  pd(14,09) = pd(14,09) + rrt(424) * density(12) 
  pd(14,12) = pd(14,12) + rrt(424) * density(09) 
  pd(08,09) = pd(08,09) + rrt(425) * density(13) 
  pd(08,13) = pd(08,13) + rrt(425) * density(09) 
  pd(09,09) = pd(09,09) - rrt(425) * density(13) 
  pd(09,13) = pd(09,13) - rrt(425) * density(09) 
  pd(13,09) = pd(13,09) - rrt(425) * density(13) 
  pd(13,13) = pd(13,13) - rrt(425) * density(09) 
  pd(15,09) = pd(15,09) + rrt(425) * density(13) 
  pd(15,13) = pd(15,13) + rrt(425) * density(09) 
  pd(08,09) = pd(08,09) + rrt(426) * density(14) 
  pd(08,14) = pd(08,14) + rrt(426) * density(09) 
  pd(09,09) = pd(09,09) - rrt(426) * density(14) 
  pd(09,14) = pd(09,14) - rrt(426) * density(09) 
  pd(14,09) = pd(14,09) - rrt(426) * density(14) 
  pd(14,14) = pd(14,14) - rrt(426) * density(09) 
  pd(16,09) = pd(16,09) + rrt(426) * density(14) 
  pd(16,14) = pd(16,14) + rrt(426) * density(09) 
  pd(08,09) = pd(08,09) + rrt(427) * density(15) 
  pd(08,15) = pd(08,15) + rrt(427) * density(09) 
  pd(09,09) = pd(09,09) - rrt(427) * density(15) 
  pd(09,15) = pd(09,15) - rrt(427) * density(09) 
  pd(15,09) = pd(15,09) - rrt(427) * density(15) 
  pd(15,15) = pd(15,15) - rrt(427) * density(09) 
  pd(17,09) = pd(17,09) + rrt(427) * density(15) 
  pd(17,15) = pd(17,15) + rrt(427) * density(09) 
  pd(02,03) = pd(02,03) + rrt(428) * density(11) 
  pd(02,11) = pd(02,11) + rrt(428) * density(03) 
  pd(03,03) = pd(03,03) - rrt(428) * density(11) 
  pd(03,11) = pd(03,11) - rrt(428) * density(03) 
  pd(07,03) = pd(07,03) + rrt(428) * density(11) 
  pd(07,11) = pd(07,11) + rrt(428) * density(03) 
  pd(11,03) = pd(11,03) - rrt(428) * density(11) 
  pd(11,11) = pd(11,11) - rrt(428) * density(03) 
  pd(03,03) = pd(03,03) - rrt(429) * density(12) 
  pd(03,12) = pd(03,12) - rrt(429) * density(03) 
  pd(07,03) = pd(07,03) + rrt(429) * density(12) 
  pd(07,12) = pd(07,12) + rrt(429) * density(03) 
  pd(10,03) = pd(10,03) + rrt(429) * density(12) 
  pd(10,12) = pd(10,12) + rrt(429) * density(03) 
  pd(12,03) = pd(12,03) - rrt(429) * density(12) 
  pd(12,12) = pd(12,12) - rrt(429) * density(03) 
  pd(03,03) = pd(03,03) - rrt(430) * density(13) 
  pd(03,13) = pd(03,13) - rrt(430) * density(03) 
  pd(07,03) = pd(07,03) + rrt(430) * density(13) 
  pd(07,13) = pd(07,13) + rrt(430) * density(03) 
  pd(11,03) = pd(11,03) + rrt(430) * density(13) 
  pd(11,13) = pd(11,13) + rrt(430) * density(03) 
  pd(13,03) = pd(13,03) - rrt(430) * density(13) 
  pd(13,13) = pd(13,13) - rrt(430) * density(03) 
  pd(03,03) = pd(03,03) - rrt(431) * density(14) 
  pd(03,14) = pd(03,14) - rrt(431) * density(03) 
  pd(07,03) = pd(07,03) + rrt(431) * density(14) 
  pd(07,14) = pd(07,14) + rrt(431) * density(03) 
  pd(12,03) = pd(12,03) + rrt(431) * density(14) 
  pd(12,14) = pd(12,14) + rrt(431) * density(03) 
  pd(14,03) = pd(14,03) - rrt(431) * density(14) 
  pd(14,14) = pd(14,14) - rrt(431) * density(03) 
  pd(03,03) = pd(03,03) - rrt(432) * density(15) 
  pd(03,15) = pd(03,15) - rrt(432) * density(03) 
  pd(07,03) = pd(07,03) + rrt(432) * density(15) 
  pd(07,15) = pd(07,15) + rrt(432) * density(03) 
  pd(13,03) = pd(13,03) + rrt(432) * density(15) 
  pd(13,15) = pd(13,15) + rrt(432) * density(03) 
  pd(15,03) = pd(15,03) - rrt(432) * density(15) 
  pd(15,15) = pd(15,15) - rrt(432) * density(03) 
  pd(03,03) = pd(03,03) - rrt(433) * density(16) 
  pd(03,16) = pd(03,16) - rrt(433) * density(03) 
  pd(07,03) = pd(07,03) + rrt(433) * density(16) 
  pd(07,16) = pd(07,16) + rrt(433) * density(03) 
  pd(14,03) = pd(14,03) + rrt(433) * density(16) 
  pd(14,16) = pd(14,16) + rrt(433) * density(03) 
  pd(16,03) = pd(16,03) - rrt(433) * density(16) 
  pd(16,16) = pd(16,16) - rrt(433) * density(03) 
  pd(03,03) = pd(03,03) - rrt(434) * density(17) 
  pd(03,17) = pd(03,17) - rrt(434) * density(03) 
  pd(07,03) = pd(07,03) + rrt(434) * density(17) 
  pd(07,17) = pd(07,17) + rrt(434) * density(03) 
  pd(15,03) = pd(15,03) + rrt(434) * density(17) 
  pd(15,17) = pd(15,17) + rrt(434) * density(03) 
  pd(17,03) = pd(17,03) - rrt(434) * density(17) 
  pd(17,17) = pd(17,17) - rrt(434) * density(03) 
  pd(02,07) = pd(02,07) + rrt(435) * density(11) 
  pd(02,11) = pd(02,11) + rrt(435) * density(07) 
  pd(07,07) = pd(07,07) - rrt(435) * density(11) 
  pd(07,11) = pd(07,11) - rrt(435) * density(07) 
  pd(08,07) = pd(08,07) + rrt(435) * density(11) 
  pd(08,11) = pd(08,11) + rrt(435) * density(07) 
  pd(11,07) = pd(11,07) - rrt(435) * density(11) 
  pd(11,11) = pd(11,11) - rrt(435) * density(07) 
  pd(07,07) = pd(07,07) - rrt(436) * density(12) 
  pd(07,12) = pd(07,12) - rrt(436) * density(07) 
  pd(08,07) = pd(08,07) + rrt(436) * density(12) 
  pd(08,12) = pd(08,12) + rrt(436) * density(07) 
  pd(10,07) = pd(10,07) + rrt(436) * density(12) 
  pd(10,12) = pd(10,12) + rrt(436) * density(07) 
  pd(12,07) = pd(12,07) - rrt(436) * density(12) 
  pd(12,12) = pd(12,12) - rrt(436) * density(07) 
  pd(07,07) = pd(07,07) - rrt(437) * density(13) 
  pd(07,13) = pd(07,13) - rrt(437) * density(07) 
  pd(08,07) = pd(08,07) + rrt(437) * density(13) 
  pd(08,13) = pd(08,13) + rrt(437) * density(07) 
  pd(11,07) = pd(11,07) + rrt(437) * density(13) 
  pd(11,13) = pd(11,13) + rrt(437) * density(07) 
  pd(13,07) = pd(13,07) - rrt(437) * density(13) 
  pd(13,13) = pd(13,13) - rrt(437) * density(07) 
  pd(07,07) = pd(07,07) - rrt(438) * density(14) 
  pd(07,14) = pd(07,14) - rrt(438) * density(07) 
  pd(08,07) = pd(08,07) + rrt(438) * density(14) 
  pd(08,14) = pd(08,14) + rrt(438) * density(07) 
  pd(12,07) = pd(12,07) + rrt(438) * density(14) 
  pd(12,14) = pd(12,14) + rrt(438) * density(07) 
  pd(14,07) = pd(14,07) - rrt(438) * density(14) 
  pd(14,14) = pd(14,14) - rrt(438) * density(07) 
  pd(07,07) = pd(07,07) - rrt(439) * density(15) 
  pd(07,15) = pd(07,15) - rrt(439) * density(07) 
  pd(08,07) = pd(08,07) + rrt(439) * density(15) 
  pd(08,15) = pd(08,15) + rrt(439) * density(07) 
  pd(13,07) = pd(13,07) + rrt(439) * density(15) 
  pd(13,15) = pd(13,15) + rrt(439) * density(07) 
  pd(15,07) = pd(15,07) - rrt(439) * density(15) 
  pd(15,15) = pd(15,15) - rrt(439) * density(07) 
  pd(07,07) = pd(07,07) - rrt(440) * density(16) 
  pd(07,16) = pd(07,16) - rrt(440) * density(07) 
  pd(08,07) = pd(08,07) + rrt(440) * density(16) 
  pd(08,16) = pd(08,16) + rrt(440) * density(07) 
  pd(14,07) = pd(14,07) + rrt(440) * density(16) 
  pd(14,16) = pd(14,16) + rrt(440) * density(07) 
  pd(16,07) = pd(16,07) - rrt(440) * density(16) 
  pd(16,16) = pd(16,16) - rrt(440) * density(07) 
  pd(07,07) = pd(07,07) - rrt(441) * density(17) 
  pd(07,17) = pd(07,17) - rrt(441) * density(07) 
  pd(08,07) = pd(08,07) + rrt(441) * density(17) 
  pd(08,17) = pd(08,17) + rrt(441) * density(07) 
  pd(15,07) = pd(15,07) + rrt(441) * density(17) 
  pd(15,17) = pd(15,17) + rrt(441) * density(07) 
  pd(17,07) = pd(17,07) - rrt(441) * density(17) 
  pd(17,17) = pd(17,17) - rrt(441) * density(07) 
  pd(02,08) = pd(02,08) + rrt(442) * density(11) 
  pd(02,11) = pd(02,11) + rrt(442) * density(08) 
  pd(08,08) = pd(08,08) - rrt(442) * density(11) 
  pd(08,11) = pd(08,11) - rrt(442) * density(08) 
  pd(09,08) = pd(09,08) + rrt(442) * density(11) 
  pd(09,11) = pd(09,11) + rrt(442) * density(08) 
  pd(11,08) = pd(11,08) - rrt(442) * density(11) 
  pd(11,11) = pd(11,11) - rrt(442) * density(08) 
  pd(08,08) = pd(08,08) - rrt(443) * density(12) 
  pd(08,12) = pd(08,12) - rrt(443) * density(08) 
  pd(09,08) = pd(09,08) + rrt(443) * density(12) 
  pd(09,12) = pd(09,12) + rrt(443) * density(08) 
  pd(10,08) = pd(10,08) + rrt(443) * density(12) 
  pd(10,12) = pd(10,12) + rrt(443) * density(08) 
  pd(12,08) = pd(12,08) - rrt(443) * density(12) 
  pd(12,12) = pd(12,12) - rrt(443) * density(08) 
  pd(08,08) = pd(08,08) - rrt(444) * density(13) 
  pd(08,13) = pd(08,13) - rrt(444) * density(08) 
  pd(09,08) = pd(09,08) + rrt(444) * density(13) 
  pd(09,13) = pd(09,13) + rrt(444) * density(08) 
  pd(11,08) = pd(11,08) + rrt(444) * density(13) 
  pd(11,13) = pd(11,13) + rrt(444) * density(08) 
  pd(13,08) = pd(13,08) - rrt(444) * density(13) 
  pd(13,13) = pd(13,13) - rrt(444) * density(08) 
  pd(08,08) = pd(08,08) - rrt(445) * density(14) 
  pd(08,14) = pd(08,14) - rrt(445) * density(08) 
  pd(09,08) = pd(09,08) + rrt(445) * density(14) 
  pd(09,14) = pd(09,14) + rrt(445) * density(08) 
  pd(12,08) = pd(12,08) + rrt(445) * density(14) 
  pd(12,14) = pd(12,14) + rrt(445) * density(08) 
  pd(14,08) = pd(14,08) - rrt(445) * density(14) 
  pd(14,14) = pd(14,14) - rrt(445) * density(08) 
  pd(08,08) = pd(08,08) - rrt(446) * density(15) 
  pd(08,15) = pd(08,15) - rrt(446) * density(08) 
  pd(09,08) = pd(09,08) + rrt(446) * density(15) 
  pd(09,15) = pd(09,15) + rrt(446) * density(08) 
  pd(13,08) = pd(13,08) + rrt(446) * density(15) 
  pd(13,15) = pd(13,15) + rrt(446) * density(08) 
  pd(15,08) = pd(15,08) - rrt(446) * density(15) 
  pd(15,15) = pd(15,15) - rrt(446) * density(08) 
  pd(08,08) = pd(08,08) - rrt(447) * density(16) 
  pd(08,16) = pd(08,16) - rrt(447) * density(08) 
  pd(09,08) = pd(09,08) + rrt(447) * density(16) 
  pd(09,16) = pd(09,16) + rrt(447) * density(08) 
  pd(14,08) = pd(14,08) + rrt(447) * density(16) 
  pd(14,16) = pd(14,16) + rrt(447) * density(08) 
  pd(16,08) = pd(16,08) - rrt(447) * density(16) 
  pd(16,16) = pd(16,16) - rrt(447) * density(08) 
  pd(08,08) = pd(08,08) - rrt(448) * density(17) 
  pd(08,17) = pd(08,17) - rrt(448) * density(08) 
  pd(09,08) = pd(09,08) + rrt(448) * density(17) 
  pd(09,17) = pd(09,17) + rrt(448) * density(08) 
  pd(15,08) = pd(15,08) + rrt(448) * density(17) 
  pd(15,17) = pd(15,17) + rrt(448) * density(08) 
  pd(17,08) = pd(17,08) - rrt(448) * density(17) 
  pd(17,17) = pd(17,17) - rrt(448) * density(08) 
  pd(22,23) = pd(22,23) + rrt(449) 
  pd(23,23) = pd(23,23) - rrt(449) 
  pd(23,25) = pd(23,25) + rrt(450) 
  pd(25,25) = pd(25,25) - rrt(450) 
  pd(02,22) = pd(02,22) + rrt(451) 
  pd(22,22) = pd(22,22) - rrt(451) 
  pd(02,24) = pd(02,24) + rrt(452) 
  pd(24,24) = pd(24,24) - rrt(452) 
  pd(16,17) = pd(16,17) + rrt(453) 
  pd(17,17) = pd(17,17) - rrt(453) 
  pd(15,16) = pd(15,16) + rrt(454) 
  pd(16,16) = pd(16,16) - rrt(454) 
  pd(14,15) = pd(14,15) + rrt(455) 
  pd(15,15) = pd(15,15) - rrt(455) 
  pd(13,14) = pd(13,14) + rrt(456) 
  pd(14,14) = pd(14,14) - rrt(456) 
  pd(12,13) = pd(12,13) + rrt(457) 
  pd(13,13) = pd(13,13) - rrt(457) 
  pd(11,12) = pd(11,12) + rrt(458) 
  pd(12,12) = pd(12,12) - rrt(458) 
  pd(10,11) = pd(10,11) + rrt(459) 
  pd(11,11) = pd(11,11) - rrt(459) 
  pd(02,10) = pd(02,10) + rrt(460) 
  pd(10,10) = pd(10,10) - rrt(460) 
  pd(03,21) = pd(03,21) + rrt(461) 
  pd(21,21) = pd(21,21) - rrt(461) 
  pd(08,09) = pd(08,09) + rrt(462) 
  pd(09,09) = pd(09,09) - rrt(462) 
  pd(07,08) = pd(07,08) + rrt(463) 
  pd(08,08) = pd(08,08) - rrt(463) 
  pd(03,07) = pd(03,07) + rrt(464) 
  pd(07,07) = pd(07,07) - rrt(464) 
  pd(02,28) = pd(02,28) + rrt(465) * density(49) 
  pd(02,49) = pd(02,49) + rrt(465) * density(28) 
  pd(28,28) = pd(28,28) - rrt(465) * density(49) 
  pd(28,49) = pd(28,49) - rrt(465) * density(28) 
  pd(49,28) = pd(49,28) - rrt(465) * density(49) 
  pd(49,49) = pd(49,49) - rrt(465) * density(28) 
  pd(51,28) = pd(51,28) + rrt(465) * density(49) 
  pd(51,49) = pd(51,49) + rrt(465) * density(28) 
  pd(03,29) = pd(03,29) + rrt(466) * density(50) 
  pd(03,50) = pd(03,50) + rrt(466) * density(29) 
  pd(29,29) = pd(29,29) - rrt(466) * density(50) 
  pd(29,50) = pd(29,50) - rrt(466) * density(29) 
  pd(50,29) = pd(50,29) - rrt(466) * density(50) 
  pd(50,50) = pd(50,50) - rrt(466) * density(29) 
  pd(51,29) = pd(51,29) + rrt(466) * density(50) 
  pd(51,50) = pd(51,50) + rrt(466) * density(29) 
  if( ldensity_constant ) then
    do i = 1, species_max
      if( density_constant(i) ) pd(i,:) = 0.0d0
    enddo
  endif
  if( lgas_heating ) then
    pd(52,3) = eV_to_K * ZDPlasKin_cfg(11)
    pd(52,:) = pd(52,:) * ZDPlasKin_cfg(13)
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
                        lreaction_block, rrt
  implicit none
  double precision, intent(in) :: Time
  double precision :: Tgas
  double precision :: EN
  double precision :: Te
  double precision :: ANY_NEUTRAL
  DOUBLE PRECISION :: TEE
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
  rrt(019) = 4.64D-10*TE**0.50*EXP(-8.82D4/TE)
  rrt(020) = rrt(19)
  rrt(021) = bolsig_rates(bolsig_pointer(19))
  rrt(022) = bolsig_rates(bolsig_pointer(20))
  rrt(023) = 4.64D-10*TE**0.50*EXP(-9.98D4/TE)
  rrt(024) = bolsig_rates(bolsig_pointer(21))
  rrt(025) = bolsig_rates(bolsig_pointer(22))
  rrt(026) = bolsig_rates(bolsig_pointer(23))
  rrt(027) = bolsig_rates(bolsig_pointer(24))
  rrt(028) = bolsig_rates(bolsig_pointer(25))
  rrt(029) = bolsig_rates(bolsig_pointer(26))
  rrt(030) = bolsig_rates(bolsig_pointer(27))
  rrt(031) = bolsig_rates(bolsig_pointer(28))
  rrt(032) = bolsig_rates(bolsig_pointer(29))
  rrt(033) = bolsig_rates(bolsig_pointer(30))
  rrt(034) = bolsig_rates(bolsig_pointer(31))
  rrt(035) = bolsig_rates(bolsig_pointer(32))
  rrt(036) = bolsig_rates(bolsig_pointer(33))
  rrt(037) = bolsig_rates(bolsig_pointer(34))
  rrt(038) = bolsig_rates(bolsig_pointer(35))
  rrt(039) = bolsig_rates(bolsig_pointer(36))
  rrt(040) = bolsig_rates(bolsig_pointer(37))
  rrt(041) = bolsig_rates(bolsig_pointer(38))
  rrt(042) = bolsig_rates(bolsig_pointer(39))
  rrt(043) = bolsig_rates(bolsig_pointer(40))
  rrt(044) = bolsig_rates(bolsig_pointer(41))
  rrt(045) = bolsig_rates(bolsig_pointer(42))
  rrt(046) = bolsig_rates(bolsig_pointer(43))
  rrt(047) = bolsig_rates(bolsig_pointer(44))
  rrt(048) = bolsig_rates(bolsig_pointer(45))
  rrt(049) = bolsig_rates(bolsig_pointer(46))
  rrt(050) = bolsig_rates(bolsig_pointer(47))
  rrt(051) = bolsig_rates(bolsig_pointer(48))
  rrt(052) = bolsig_rates(bolsig_pointer(49))
  rrt(053) = bolsig_rates(bolsig_pointer(50))
  rrt(054) = bolsig_rates(bolsig_pointer(51))
  rrt(055) = bolsig_rates(bolsig_pointer(52))
  rrt(056) = bolsig_rates(bolsig_pointer(53))
  rrt(057) = bolsig_rates(bolsig_pointer(54))
  rrt(058) = bolsig_rates(bolsig_pointer(55))
  rrt(059) = bolsig_rates(bolsig_pointer(56))
  rrt(060) = bolsig_rates(bolsig_pointer(57))
  rrt(061) = bolsig_rates(bolsig_pointer(58))
  rrt(062) = bolsig_rates(bolsig_pointer(59))
  rrt(063) = bolsig_rates(bolsig_pointer(60))
  rrt(064) = bolsig_rates(bolsig_pointer(61))
  rrt(065) = bolsig_rates(bolsig_pointer(62))
  rrt(066) = bolsig_rates(bolsig_pointer(63))
  rrt(067) = bolsig_rates(bolsig_pointer(64))
  rrt(068) = bolsig_rates(bolsig_pointer(65))
  rrt(069) = 1.70D-33*1.0D0
  rrt(070) = rrt(69)
  rrt(071) = 1.00D-32*1.0D0
  rrt(072) = rrt(71)
  rrt(073) = 2.40D-33*1.0D0
  rrt(074) = rrt(73)
  rrt(075) = 1.40D-32*1.0D0
  rrt(076) = rrt(75)
  rrt(077) = 8.30D-34*EXP(500.0D0/TGAS)*1.0D0
  rrt(078) = rrt(77)
  rrt(079) = 8.80D-33*(300.0D0/TGAS)**0.60
  rrt(080) = 8.30D-33*(300.0D0/TGAS)
  rrt(081) = 1.00D-33*1.0D0
  rrt(082) = rrt(81)
  rrt(083) = rrt(71)
  rrt(084) = rrt(71)
  rrt(085) = 5.50D-30*1.0D0
  rrt(086) = rrt(85)
  rrt(087) = 2.50D-35*(TGAS/300.0D0)*EXP(1700.0D0/TGAS)*1.0D0
  rrt(088) = rrt(87)
  rrt(089) = 2.60D-37*1.0D0
  rrt(090) = rrt(89)
  rrt(091) = 1.0D-34*ANY_NEUTRAL
  rrt(092) = 1.00D-29
  rrt(093) = (1/380)*2.00D-25*(300.0D0/TGAS)**2.5
  rrt(094) = rrt(93)
  rrt(095) = rrt(93)
  rrt(096) = rrt(93)
  rrt(097) = rrt(93)
  rrt(098) = rrt(93)
  rrt(099) = rrt(93)
  rrt(100) = rrt(93)
  rrt(101) = rrt(93)
  rrt(102) = rrt(93)
  rrt(103) = rrt(93)
  rrt(104) = rrt(93)
  rrt(105) = rrt(93)
  rrt(106) = rrt(93)
  rrt(107) = rrt(93)
  rrt(108) = rrt(93)
  rrt(109) = rrt(93)
  rrt(110) = rrt(93)
  rrt(111) = rrt(93)
  rrt(112) = rrt(93)
  rrt(113) = 3.00D-08*(300.0D0/TE)**0.50
  rrt(114) = 1.10D-07*(300.0D0/TE)**0.97
  rrt(115) = 4.50D-08*(300.0D0/TE)**0.97
  rrt(116) = 9.00D-08*(300.0D0/TE)**0.39
  rrt(117) = 8.10D-08*(300.0D0/TE)**0.39
  rrt(118) = 9.00D-09*(300.0D0/TE)**0.39
  rrt(119) = 2.00D-07*(300.0D0/TE)**0.50
  rrt(120) = 2.30D-06*(300.0D0/TE)**0.53
  rrt(121) = 3.13D-7*TEE**(-0.41)
  rrt(122) = 7.10D-07*(300.0D0/TE)**0.72
  rrt(123) = 3.50D-12*(300.0D0/TE)**0.53*EXP(3.2D0/TE)
  rrt(124) = 3.50D-12*(300.0D0/TE)**0.75
  rrt(125) = 4.30D-08*(300.0D0/TE)**0.50
  rrt(126) = 9.21D-08*(300.0D0/TE)**0.79*EXP(-17.1D0/TE)
  rrt(127) = 1.78D-07*(300.0D0/TE)**0.80*EXP(-17.1D0/TE)
  rrt(128) = 1.55D-07*(300.0D0/TE)**0.50
  rrt(129) = rrt(128)
  rrt(130) = 4.72D-08*(300.0D0/TE)**0.60
  rrt(131) = 3.77D-08*(300.0D0/TE)**0.60
  rrt(132) = 8.49D-07*(300.0D0/TE)**0.60
  rrt(133) = 1.92D-08*(300.0D0/TE)**0.84
  rrt(134) = 1.29D-19*(300.0D0/TE)**4.50
  rrt(135) = 1.61D-19*(300.0D0/TE)**4.50
  rrt(136) = 2.08D-19*(300.0D0/TE)**4.50
  rrt(137) = 1.99D-19*(300.0D0/TE)**4.50
  rrt(138) = 4.30D-07*(300.0D0/TE)**0.50
  rrt(139) = rrt(138)
  rrt(140) = 9.35D-21*(300.0D0/TE)**2.50
  rrt(141) = rrt(140)
  rrt(142) = 4.30D-8*(0.026/TE)**0.5
  rrt(143) = 1.02D-7*(0.026/TE)**0.5
  rrt(144) = 1.98D-7*(0.026/TE)**0.5
  rrt(145) = 1.55D-7*(0.026/TE)**0.5
  rrt(146) = rrt(145)
  rrt(147) = 8.01D-7*(0.026/TE)**0.605
  rrt(148) = 1.23D-7*(0.026/TE)**0.605
  rrt(149) = 7.1D-7*(0.026/TE)**0.72
  rrt(150) = 5D-11
  rrt(151) = 5.4D-11*EXP(-165/TGAS)
  rrt(152) = 5D-14*(TGAS/300)
  rrt(153) = 1.7D-12*(TGAS/300)**1.5
  rrt(154) = 8.5D-11
  rrt(155) = 6.6D-11*EXP(-1840/TGAS)
  rrt(156) = 1.2D-10
  rrt(157) = 1.2D-10
  rrt(158) = 1.66D-12
  rrt(159) = 5.4D-11*EXP(-6492/TGAS)
  rrt(160) = 8.4D-14*(TGAS/300)**4.1*EXP(-4760/TGAS)
  rrt(161) = 5.07D-15*(298.0D0/TGAS)**3.53*EXP(-278.0D0/TGAS)
  rrt(162) = 4.17D-8*EXP(-47149.0D0/TGAS)*ANY_NEUTRAL
  rrt(163) = 1.05D-9*EXP(-47029.0D0/TGAS)*ANY_NEUTRAL
  rrt(164) = 3.90D-10*EXP(-15775.0D0/TGAS)
  rrt(165) = 5.27D-10*(298/TGAS)**0.5*EXP(-74453.0D0/TGAS)
  rrt(166) = 3.50D-11*EXP(-7758.0D0/TGAS)
  rrt(167) = 2.33D-14*(298.0D0/TGAS)**3.41*EXP(-7350.0D0/TGAS)
  rrt(168) = 2.99D-13*EXP(-7600.0D0/TGAS)*2
  rrt(169) = 8.6D-11
  rrt(170) = 1.5D-10
  rrt(171) = 1.2D-10
  rrt(172) = 1.6D-10
  rrt(173) = 1.5D-10
  rrt(174) = 2.3D-10
  rrt(175) = 4.5D-11
  rrt(176) = 1.1D-10
  rrt(177) = 5.70D-9
  rrt(178) = 6.40D-10
  rrt(179) = 8.50D-11
  rrt(180) = 1.90D-13
  rrt(181) = 1.00D-11*EXP(-30500.0D0/TGAS)
  rrt(182) = 2.50D-11
  rrt(183) = 3.00D-11
  rrt(184) = 1.00D-10
  rrt(185) = 3.00D-11
  rrt(186) = 3.00D-11
  rrt(187) = 3.00D-11
  rrt(188) = 4.60D-10*EXP(-28900.0D0/TGAS)
  rrt(189) = 2.30D-14*EXP(-510/TGAS)
  rrt(190) = 2.30D-12
  rrt(191) = 1.10D-10
  rrt(192) = 2.00D-18
  rrt(193) = 1.80D-12
  rrt(194) = 2.50D-14
  rrt(195) = 1.58D-01
  rrt(196) = 2.04D-05
  rrt(197) = 9.00D-02
  rrt(198) = 2.00D-7*(300.0D0/TGAS)
  rrt(199) = rrt(198)
  rrt(200) = rrt(198)
  rrt(201) = rrt(198)
  rrt(202) = rrt(198)
  rrt(203) = 1.95D-9
  rrt(204) = 2.00D-9
  rrt(205) = 2.12D-10
  rrt(206) = 2.00D-9
  rrt(207) = 2.00D-9
  rrt(208) = 6.5D-10
  rrt(209) = 2.30D-9
  rrt(210) = 6.00D-10
  rrt(211) = 1.15D-9
  rrt(212) = 2.10D-9
  rrt(213) = 3.00D-10
  rrt(214) = 6.60D-11
  rrt(215) = 9.00D-30*EXP(400.0D0/TGAS)
  rrt(216) = 1.70D-29*(300.0D0/TGAS)**2.1
  rrt(217) = 5.20D-29*(300.0D0/TGAS)**2.2
  rrt(218) = 1.00D-11
  rrt(219) = 2.10D-16*EXP(TGAS/121.0D0)
  rrt(220) = 6.0D-27*(300D0/TE)**1.5*ANY_NEUTRAL
  rrt(221) = 2.49D-29*TEE**(-1.5)*ANY_NEUTRAL
  rrt(222) = 2.60D-11
  rrt(223) = 1.50D-11
  rrt(224) = 2.00D-11
  rrt(225) = 3.70D-16
  rrt(226) = 5.0D-13
  rrt(227) = 1.0D-11
  rrt(228) = 1.41D-09/TGAS**0.09*EXP(-73558.2D0/TGAS)
  rrt(229) = 4.00D-12
  rrt(230) = 2.00D-12
  rrt(231) = 4.00D-11*(300/TGAS)**(2.0D0/3.0D0)
  rrt(232) = 3.00D-16
  rrt(233) = 3.00D-10
  rrt(234) = 1.50D-10
  rrt(235) = 2.00D-12
  rrt(236) = 5.00D-11
  rrt(237) = 2.00D-10*EXP(-3500.0D0/TGAS)
  rrt(238) = 1.60D-10
  rrt(239) = 1.0D-12
  rrt(240) = 4.0D-12
  rrt(241) = 3.00D-11
  rrt(242) = 3.00D-11
  rrt(243) = 3.00D-11
  rrt(244) = 3.00D-11
  rrt(245) = rrt(228)
  rrt(246) = 2.00D-12
  rrt(247) = rrt(228)
  rrt(248) = 3.30D-11
  rrt(249) = 3.30D-11*EXP(-42700.0D0/TGAS)
  rrt(250) = 4.60D-10
  rrt(251) = 1.00D-11
  rrt(252) = 3.30D-11
  rrt(253) = 5.00D-11
  rrt(254) = 3.30D-11
  rrt(255) = rrt(228)
  rrt(256) = KVT10_N2N*EXP(-7061.26D0/TGAS)
  rrt(257) = KVT10_N2N*EXP(-6834.95D0/TGAS)
  rrt(258) = KVT10_N2N*EXP(-6616.19D0/TGAS)
  rrt(259) = KVT10_N2N*EXP(-6397.44D0/TGAS)
  rrt(260) = KVT10_N2N*EXP(-6171.14D0/TGAS)
  rrt(261) = KVT10_N2N*EXP(-5952.39D0/TGAS)
  rrt(262) = KVT10_N2N*EXP(-5726.09D0/TGAS)
  rrt(263) = KVT10_N2N*EXP(-5507.34D0/TGAS)
  rrt(264) = KVT10_N2N2
  rrt(265) = KVT10_N2N2*2.01*EXP(0.86D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(266) = KVT10_N2N2*3.04*EXP(1.72D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(267) = KVT10_N2N2*4.08*EXP(2.59D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(268) = KVT10_N2N2*5.13*EXP(3.45D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(269) = KVT10_N2N2*6.19*EXP(4.31D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(270) = KVT10_N2N2*7.27*EXP(5.17D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(271) = KVT10_N2N2*8.36*EXP(6.03D0*(14.0/TGAS)**(1.0D0/3.0D0))
  rrt(272) = KVT10_N2H2
  rrt(273) = KVT10_N2H2*2.01*EXP(1.73D0*(1.87/TGAS)**0.5D0)
  rrt(274) = KVT10_N2H2*3.04*EXP(3.45D0*(1.87/TGAS)**0.5D0)
  rrt(275) = KVT10_N2H2*4.08*EXP(5.18D0*(1.87/TGAS)**0.5D0)
  rrt(276) = KVT10_N2H2*5.13*EXP(6.90D0*(1.87/TGAS)**0.5D0)
  rrt(277) = KVT10_N2H2*6.19*EXP(8.63D0*(1.87/TGAS)**0.5D0)
  rrt(278) = KVT10_N2H2*7.27*EXP(10.4D0*(1.87/TGAS)**0.5D0)
  rrt(279) = KVT10_N2H2*8.36*EXP(12.1D0*(1.87/TGAS)**0.5D0)
  rrt(280) = KVT10_N2H*EXP(-7146.63D0/TGAS)
  rrt(281) = KVT10_N2H*EXP(-6781.07D0/TGAS)
  rrt(282) = KVT10_N2H*EXP(-6427.70D0/TGAS)
  rrt(283) = KVT10_N2H*EXP(-6074.33D0/TGAS)
  rrt(284) = KVT10_N2H*EXP(-5708.77D0/TGAS)
  rrt(285) = KVT10_N2H*EXP(-5355.40D0/TGAS)
  rrt(286) = KVT10_N2H*EXP(-4989.84D0/TGAS)
  rrt(287) = KVT10_N2H*EXP(-4636.47D0/TGAS)
  rrt(288) = KVT10_H2H2
  rrt(289) = KVT10_H2H2*2.06*EXP(14.91*(1.0D0/TGAS)**0.5)
  rrt(290) = KVT10_H2H2*3.18*EXP(29.82*(1.0D0/TGAS)**0.5)
  rrt(291) = KVT10_H2N2
  rrt(292) = KVT10_H2N2*2.06*EXP(14.91*(1.87D0/TGAS)**0.5)
  rrt(293) = KVT10_H2N2*3.18*EXP(29.82*(1.87D0/TGAS)**0.5)
  rrt(294) = KVT10_H2H
  rrt(295) = KVT10_H2H*2.06*EXP(14.91*(6.67D-1/TGAS)**0.5)
  rrt(296) = KVT10_H2H*3.18*EXP(29.82*(6.67D-1/TGAS)**0.5)
  rrt(297) = KVV10_N2N2*2.01*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(298) = KVV10_N2N2*3.04*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(299) = KVV10_N2N2*4.08*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(300) = KVV10_N2N2*5.13*EXP(6.90D0*(14.0D0/TGAS)**0.5)
  rrt(301) = KVV10_N2N2*6.19*EXP(8.63D0*(14.0D0/TGAS)**0.5)
  rrt(302) = KVV10_N2N2*7.27*EXP(10.4D0*(14.0D0/TGAS)**0.5)
  rrt(303) = KVV10_N2N2*8.36*EXP(12.1D0*(14.0D0/TGAS)**0.5)
  rrt(304) = rrt(297)
  rrt(305) = KVV10_N2N2*6.11*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(306) = KVV10_N2N2*8.20*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(307) = KVV10_N2N2*10.3*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(308) = KVV10_N2N2*12.5*EXP(6.90D0*(14.0D0/TGAS)**0.5)
  rrt(309) = KVV10_N2N2*14.6*EXP(8.63D0*(14.0D0/TGAS)**0.5)
  rrt(310) = KVV10_N2N2*16.8*EXP(10.4D0*(14.0D0/TGAS)**0.5)
  rrt(311) = rrt(298)
  rrt(312) = rrt(305)
  rrt(313) = KVV10_N2N2*12.4*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(314) = KVV10_N2N2*15.6*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(315) = KVV10_N2N2*18.8*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(316) = KVV10_N2N2*22.1*EXP(6.90D0*(14.0D0/TGAS)**0.5)
  rrt(317) = KVV10_N2N2*25.4*EXP(8.63D0*(14.0D0/TGAS)**0.5)
  rrt(318) = rrt(299)
  rrt(319) = rrt(306)
  rrt(320) = rrt(313)
  rrt(321) = KVV10_N2N2*20.9*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(322) = KVV10_N2N2*25.2*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(323) = KVV10_N2N2*29.6*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(324) = KVV10_N2N2*34.1*EXP(6.90D0*(14.0D0/TGAS)**0.5)
  rrt(325) = rrt(300)
  rrt(326) = rrt(307)
  rrt(327) = rrt(314)
  rrt(328) = rrt(321)
  rrt(329) = KVV10_N2N2*31.7*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(330) = KVV10_N2N2*37.3*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(331) = KVV10_N2N2*42.9*EXP(5.18D0*(14.0D0/TGAS)**0.5)
  rrt(332) = rrt(301)
  rrt(333) = rrt(308)
  rrt(334) = rrt(315)
  rrt(335) = rrt(322)
  rrt(336) = rrt(329)
  rrt(337) = KVV10_N2N2*45.0*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(338) = KVV10_N2N2*51.8*EXP(3.45D0*(14.0D0/TGAS)**0.5)
  rrt(339) = rrt(302)
  rrt(340) = rrt(309)
  rrt(341) = rrt(316)
  rrt(342) = rrt(323)
  rrt(343) = rrt(330)
  rrt(344) = rrt(337)
  rrt(345) = KVV10_N2N2*60.8*EXP(1.73D0*(14.0D0/TGAS)**0.5)
  rrt(346) = rrt(303)
  rrt(347) = rrt(310)
  rrt(348) = rrt(317)
  rrt(349) = rrt(324)
  rrt(350) = rrt(331)
  rrt(351) = rrt(338)
  rrt(352) = rrt(345)
  rrt(353) = KVV10_H2H2*2.06*EXP(0.21*(TGAS/300.0D0)**0.5)
  rrt(354) = KVV10_H2H2*3.18*EXP(0.42*(TGAS/300.0D0)**0.5)
  rrt(355) = KVV10_H2H2*2.06*EXP(0.21*(TGAS/300.0D0)**0.5)*EXP(0.236*(TGAS/300.0D0)**0.25-0.0572*(300.0D0/TGAS)**(1.0D0/3.0D0))
  rrt(356) = KVV10_H2H2*6.55*EXP(0.21*(TGAS/300.0D0)**0.5)
  rrt(357) = KVV10_H2H2*3.18*EXP(0.42*(TGAS/300.0D0)**0.5)*EXP(2*0.236*(TGAS/300.0D0)**0.25-4*0.0572*(300.0D0/TGAS)**(1.0D0/3.0D0))
  rrt(358) = KVV10_H2H2*6.55*EXP(0.21*(TGAS/300.0D0)**0.5)*EXP(0.236*(TGAS/300.0D0)**0.25-0.0572*(300.0D0/TGAS)**(1.0D0/3.0D0))
  rrt(359) = KVV10_N2H2*1.00*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(360) = KVV10_N2H2*2.01*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)
  rrt(361) = KVV10_N2H2*3.04*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(362) = KVV10_N2H2*4.07*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(363) = KVV10_N2H2*5.12*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)
  rrt(364) = KVV10_N2H2*6.18*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(365) = KVV10_N2H2*7.25*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)
  rrt(366) = KVV10_N2H2*8.34*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)
  rrt(367) = KVV10_N2H2*2.06*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(368) = KVV10_N2H2*4.14*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)
  rrt(369) = KVV10_N2H2*6.25*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(370) = KVV10_N2H2*8.38*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(371) = KVV10_N2H2*10.5*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)
  rrt(372) = KVV10_N2H2*12.7*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(373) = KVV10_N2H2*14.9*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)
  rrt(374) = KVV10_N2H2*17.2*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)
  rrt(375) = KVV10_N2H2*3.18*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(376) = KVV10_N2H2*6.39*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)
  rrt(377) = KVV10_N2H2*9.64*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(378) = KVV10_N2H2*12.9*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(379) = KVV10_N2H2*16.3*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)
  rrt(380) = KVV10_N2H2*19.6*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(381) = KVV10_N2H2*23.0*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)
  rrt(382) = KVV10_N2H2*26.5*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)
  rrt(383) = KVV10_N2H2*1.00*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(384) = KVV10_N2H2*2.01*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)*EXP(-2506.7/TGAS)
  rrt(385) = KVV10_N2H2*3.04*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(386) = KVV10_N2H2*4.07*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(387) = KVV10_N2H2*5.12*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)*EXP(-2506.7/TGAS)
  rrt(388) = KVV10_N2H2*6.18*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(389) = KVV10_N2H2*7.25*(1.5-0.5*EXP(-137.6/TGAS**0.5))*EXP(-137.6/TGAS**0.5)*EXP(-2506.7/TGAS)
  rrt(390) = KVV10_N2H2*8.34*(1.5-0.5*EXP(-144.0/TGAS**0.5))*EXP(-144.0/TGAS**0.5)*EXP(-2622.7/TGAS)
  rrt(391) = KVV10_N2H2*2.06*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(392) = KVV10_N2H2*4.14*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)*EXP(-2135.3/TGAS)
  rrt(393) = KVV10_N2H2*6.25*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(394) = KVV10_N2H2*8.38*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(395) = KVV10_N2H2*10.5*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)*EXP(-2135.3/TGAS)
  rrt(396) = KVV10_N2H2*12.7*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(397) = KVV10_N2H2*14.9*(1.5-0.5*EXP(-117.2/TGAS**0.5))*EXP(-117.2/TGAS**0.5)*EXP(-2135.3/TGAS)
  rrt(398) = KVV10_N2H2*17.2*(1.5-0.5*EXP(-123.6/TGAS**0.5))*EXP(-123.6/TGAS**0.5)*EXP(-2251.4/TGAS)
  rrt(399) = KVV10_N2H2*3.18*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.1/TGAS)
  rrt(400) = KVV10_N2H2*6.39*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)*EXP(-2321.0/TGAS)
  rrt(401) = KVV10_N2H2*9.64*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.0/TGAS)
  rrt(402) = KVV10_N2H2*12.9*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.0/TGAS)
  rrt(403) = KVV10_N2H2*16.3*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)*EXP(-2321.0/TGAS)
  rrt(404) = KVV10_N2H2*19.6*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.1/TGAS)
  rrt(405) = KVV10_N2H2*23.0*(1.5-0.5*EXP(-127.4/TGAS**0.5))*EXP(-127.4/TGAS**0.5)*EXP(-2321.0/TGAS)
  rrt(406) = KVV10_N2H2*26.5*(1.5-0.5*EXP(-133.8/TGAS**0.5))*EXP(-133.8/TGAS**0.5)*EXP(-2437.1/TGAS)
  rrt(407) = KVV11_N2H2*1.00*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(408) = KVV11_N2H2*3.03*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(409) = KVV11_N2H2*6.13*(1.5-0.5*EXP(-32.0/TGAS**0.5))*EXP(-32.0/TGAS**0.5)
  rrt(410) = KVV11_N2H2*10.3*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(411) = KVV11_N2H2*15.7*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(412) = KVV11_N2H2*22.2*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(413) = KVV11_N2H2*29.9*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)
  rrt(414) = KVV11_N2H2*2.06*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(415) = KVV11_N2H2*6.24*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(416) = KVV11_N2H2*12.6*(1.5-0.5*EXP(-48.0/TGAS**0.5))*EXP(-48.0/TGAS**0.5)
  rrt(417) = KVV11_N2H2*21.3*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(418) = KVV11_N2H2*32.2*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(419) = KVV11_N2H2*45.7*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(420) = KVV11_N2H2*61.6*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)
  rrt(421) = KVV11_N2H2*3.18*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(422) = KVV11_N2H2*9.62*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(423) = KVV11_N2H2*19.5*(1.5-0.5*EXP(-40.0/TGAS**0.5))*EXP(-40.0/TGAS**0.5)
  rrt(424) = KVV11_N2H2*32.8*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(425) = KVV11_N2H2*49.7*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(426) = KVV11_N2H2*70.4*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(427) = KVV11_N2H2*95.0*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)
  rrt(428) = KVV11_N2H2*1.00*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(429) = KVV11_N2H2*3.03*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(430) = KVV11_N2H2*6.13*(1.5-0.5*EXP(-32.0/TGAS**0.5))*EXP(-32.0/TGAS**0.5)*EXP(742.7/TGAS)
  rrt(431) = KVV11_N2H2*10.3*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(432) = KVV11_N2H2*15.7*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(433) = KVV11_N2H2*22.2*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(434) = KVV11_N2H2*29.9*(1.5-0.5*EXP(-37.0/TGAS**0.5))*EXP(-37.0/TGAS**0.5)*EXP(858.8/TGAS)
  rrt(435) = KVV11_N2H2*2.06*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(436) = KVV11_N2H2*6.24*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(437) = KVV11_N2H2*12.6*(1.5-0.5*EXP(-48.0/TGAS**0.5))*EXP(-48.0/TGAS**0.5)*EXP(1114.1/TGAS)
  rrt(438) = KVV11_N2H2*21.3*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(439) = KVV11_N2H2*32.2*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(440) = KVV11_N2H2*45.7*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(441) = KVV11_N2H2*61.6*(1.5-0.5*EXP(-53.0/TGAS**0.5))*EXP(-53.0/TGAS**0.5)*EXP(1230.1/TGAS)
  rrt(442) = KVV11_N2H2*3.18*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(443) = KVV11_N2H2*9.62*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(444) = KVV11_N2H2*19.5*(1.5-0.5*EXP(-40.0/TGAS**0.5))*EXP(-40.0/TGAS**0.5)*EXP(928.4/TGAS)
  rrt(445) = KVV11_N2H2*32.8*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(446) = KVV11_N2H2*49.7*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(447) = KVV11_N2H2*70.4*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(448) = KVV11_N2H2*95.0*(1.5-0.5*EXP(-45.0/TGAS**0.5))*EXP(-45.0/TGAS**0.5)*EXP(1044.5/TGAS)
  rrt(449) = 1.34D5
  rrt(450) = 2.45D7
  rrt(451) = 74.1
  rrt(452) = 74.1
  rrt(453) = 33.4
  rrt(454) = 33.4
  rrt(455) = 33.4
  rrt(456) = 33.4
  rrt(457) = 33.4
  rrt(458) = 33.4
  rrt(459) = 33.4
  rrt(460) = 33.4
  rrt(461) = 27.8
  rrt(462) = 27.8
  rrt(463) = 27.8
  rrt(464) = 27.8
  rrt(465) = 2.74E-15
  rrt(466) = 2.56E-15
  where( lreaction_block(:) ) rrt(:) = 0.0d0
  return
end subroutine ZDPlasKin_reac_rates
!-----------------------------------------------------------------------------------------------------------------------------------
!
! END OF FILE
!
!-----------------------------------------------------------------------------------------------------------------------------------

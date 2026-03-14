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
! Sat Mar 14 00:36:01 2026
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
  integer, parameter :: species_max = 51, species_electrons = 32, species_length = 8, reactions_max = 210, reactions_length = 34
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
  integer, parameter, private               :: bolsig_species_max = 8, bolsig_species_length = 7, bolsig_rates_max = 63 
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
  /"bolsig:NH3->NH3(A)                ","bolsig:NH3->NH3^+                 ","bolsig:NH3->NH2^++H               ",&
   "bolsig:NH3->NH^++H2               ","bolsig:NH3->N^++H2+H              ","bolsig:NH3->NH2+H^+               ",&
   "bolsig:NH3->NH+H2^+               ","bolsig:NH3->NH3^-(TOTAL)          ","bolsig:NH3->NH3(V2)(0.118EV)      ",&
   "bolsig:NH3->NH3(V4)(0.202EV)      ","bolsig:NH3->NH3(V13)(0.42EV)      ","bolsig:NH3->NH3(E1)(5.72EV)       ",&
   "bolsig:NH3->NH3(E2)(8.65EV)       ","bolsig:NH3(V2)->NH3^+             ","bolsig:NH3(V2)->NH2               ",&
   "bolsig:NH3(V2)->NH                ","bolsig:NH2->NH2^+                 ","bolsig:NH2->NH^+                  ",&
   "E+NH2=>E+NH+H                     ","E+NH2=>E+N+H2                     ","bolsig:NH->NH^+                   ",&
   "bolsig:NH->N^+                    ","E+NH=>E+N+H                       ","bolsig:H2->H^-+H                  ",&
   "bolsig:H2->H2(J0-2)(0.044EV)      ","bolsig:H2->H2(J1-3)(0.073EV)      ","bolsig:H2->H2(V1)(0.516EV)        ",&
   "bolsig:H2->H2(V2)(1EV)            ","bolsig:H2->H2(V3)(1.5EV)          ","bolsig:H2->H2(B3SIG)(8.9EV)       ",&
   "bolsig:H2->H2(B1SIG)(11.3EV)      ","bolsig:H2->H2(C3PI)(11.75EV)      ","bolsig:H2->H2(A3SIG)(11.8EV)      ",&
   "bolsig:H2->H2(C1PI)(12.4EV)       ","bolsig:H2->H2(G1SIG)(13.86EV)     ","bolsig:H2->H2(D3PI)(14.0EV)       ",&
   "bolsig:H2->H2(RYDBERG_SUM)(15.2EV)","bolsig:H2->H(15.0EV)              ","bolsig:H2->H(16.6EV)              ",&
   "bolsig:H->H^+                     ","bolsig:N2->N2(V1)                 ","bolsig:N2->N2(V1RES)              ",&
   "bolsig:N2->N2(V2)                 ","bolsig:N2->N2(V3)                 ","bolsig:N2->N2(V4)                 ",&
   "bolsig:N2->N2(V5)                 ","bolsig:N2->N2(V6)                 ","bolsig:N2->N2(V7)                 ",&
   "bolsig:N2->N2(V8)                 ","bolsig:N2->N2(A3,V0-4)            ","bolsig:N2->N2(A3,V5-9)            ",&
   "bolsig:N2->N2(A3,V10-)            ","bolsig:N2->N2(B3)                 ","bolsig:N2->N2(W3)                 "/
  data reaction_sign(55:108) &
  /"bolsig:N2->N2(B'3)                ","bolsig:N2->N2(A'1)                ","bolsig:N2->N2(A1)                 ",&
   "bolsig:N2->N2(W1)                 ","bolsig:N2->N2(C3)                 ","bolsig:N2->N2(E3)                 ",&
   "bolsig:N2->N2(A''1)               ","bolsig:N2->N2(SUM)                ","bolsig:N2->N2^+                   ",&
   "bolsig:N2->N+N(2D)                ","bolsig:N2->N+N(2P)                ","bolsig:N->N^+                     ",&
   "N+N+N2=>N2(A3)+N2                 ","N+N+H2=>N2(A3)+H2                 ","N+N+N=>N2(A3)+N                   ",&
   "N+N+H=>N2(A3)+H                   ","N+N+N2=>N2(B3)+N2                 ","N+N+H2=>N2(B3)+H2                 ",&
   "N+N+N=>N2(B3)+N                   ","N+N+H=>N2(B3)+H                   ","N+N+N2=>N2+N2                     ",&
   "N+N+H2=>N2+H2                     ","H+H+H2=>H2+H2                     ","H+H+N2=>H2+N2                     ",&
   "N+H+N2=>NH+N2                     ","N+H+H2=>NH+H2                     ","H+NH+N2=>NH2+N2                   ",&
   "H+NH+H2=>NH2+H2                   ","H+NH2+N2=>NH3+N2                  ","H+NH2+H2=>NH3+H2                  ",&
   "NH+H2+N2=>NH3+N2                  ","NH+H2+H2=>NH3+H2                  ","N+H2+N2=>NH2+N2                   ",&
   "N+H2+H2=>NH2+H2                   ","E+H2^+=>H+H                       ","E+H3^+=>H+H+H                     ",&
   "E+H3^+=>H2+H                      ","E+N2^+=>N+N                       ","E+N2^+=>N+N(2D)                   ",&
   "E+N2^+=>N+N(2P)                   ","E+N3^+=>N2+N                      ","E+N4^+=>N2+N2                     ",&
   "E+N2H^+=>N2+H                     ","E+N^+=>N                          ","E+H^+=>H                          ",&
   "E+NH^+=>N+H                       ","E+NH2^+=>NH+H                     ","E+NH2^+=>N+H+H                    ",&
   "E+NH3^+=>NH+H+H                   ","E+NH3^+=>NH2+H                    ","E+NH4^+=>NH2+H2                   ",&
   "E+NH4^+=>NH2+H+H                  ","E+NH4^+=>NH3+H                    ","E+N2H^+=>NH+N                     "/
  data reaction_sign(109:162) &
  /"E+H^++E=>H+E                      ","E+N^++E=>N+E                      ","E+N2^++E=>N2+E                    ",&
   "E+H2^++E=>H2+E                    ","E+N3^+=>N+N2(B3)                  ","E+N3^+=>N+N2(A3)                  ",&
   "E+N^++N2=>N+N2                    ","E+N2^++N2=>N2(B3)+N2              ","NH^++E=>N+H                       ",&
   "NH2^++E=>NH+H                     ","NH2^++E=>N+2H                     ","NH3^++E=>NH+2H                    ",&
   "NH3^++E=>NH2+H                    ","NH4^++E=>NH3+H                    ","NH4^++E=>NH2+2H                   ",&
   "N2H^++E=>N2+H                     ","N+NH=>H+N2                        ","H+NH=>N+H2                        ",&
   "NH+NH=>H2+N2                      ","NH+NH=>N+NH2                      ","NH+NH=>N2+2H                      ",&
   "H+NH2=>H2+NH                      ","N+NH2=>N2+2H                      ","N+NH2=>N2+H2                      ",&
   "NH+NH2=>NH3+N                     ","H2+NH2=>NH3+H                     ","H+NH3=>NH2+H2                     ",&
   "NH2+NH2=>NH+NH3                   ","NH3+ANY_NEUTRAL=>NH2+H+ANY_NEUTRAL","NH3+ANY_NEUTRAL=>NH+H2+ANY_NEUTRAL",&
   "H+NH3=>H2+NH2                     ","N+H2=>NH+H                        ","N2+H=>NH+N                        ",&
   "H2+NH=>H+NH2                      ","NH3+NH=>NH2+NH2                   ","NH2+N=>NH+NH                      ",&
   "N2(V1)+NH3=>N2+NH3(V2)            ","N2(V2)+NH3=>N2+NH3(V2)            ","N2(V3)+NH3=>N2+NH3(V2)            ",&
   "N2(V4)+NH3=>N2+NH3(V2)            ","N2(V5)+NH3=>N2+NH3(V2)            ","N2(V6)+NH3=>N2+NH3(V2)            ",&
   "N2(V7)+NH3=>N2+NH3(V2)            ","N2(V8)+NH3=>N2+NH3(V2)            ","N2(A3)+NH3=>N2+NH2+H              ",&
   "N2(A'1)+N2=>N2(B3)+N2             ","N2(A'1)+N2=>N2(C3)+N2             ","N2(B3)+H2=>N2(A3)+H2              ",&
   "N2(B3)+N2=>N2(A3)+N2              ","N2(B3)+N=>N2(A3)+N                ","N2(B3)+N2=>N2(A3)+N2(V6)          ",&
   "N2(B3)+N2(V1)=>N2(A3)+N2(V7)      ","N2(B3)+N2(V2)=>N2(A3)+N2(V8)      ","N2(C3)+N2=>N2(B3)+N2(A3)          "/
  data reaction_sign(163:210) &
  /"N(2D)+N2=>N+N2                    ","N(2D)+H2=>NH+H                    ","N(2D)+NH3=>NH+NH2                 ",&
   "N(2P)+N2=>N+N2                    ","N(2P)+N=>N(2D)+N                  ","N(2P)+H2=>H+NH                    ",&
   "N(2P)=>N(2D)                      ","N(2D)=>N                          ","N(2P)=>N                          ",&
   "H^-+H2^+=>H+H+H                   ","H^-+H3^+=>H2+H+H                  ","H^-+N2^+=>N2+H                    ",&
   "H^-+N4^+=>N2+N2+H                 ","H^-+N2H^+=>N2+H2                  ","H2^++H2=>H3^++H                   ",&
   "N^++NH3=>N2H^++H2                 ","N2^++H2=>N2H^++H                  ","H2^++N2=>H+N2H^+                  ",&
   "NH^++N2=>N2H^++N                  ","N2H^++NH3=>N2+NH4^+               ","NH^++NH3=>NH4^++N                 ",&
   "NH2^++NH3=>NH+NH4^+               ","NH3^++NH3=>NH2+NH4^+              ","N2^++N2(A3)=>N+N3^+               ",&
   "N3^++N=>N2+N2^+                   ","N2^++N2+N=>N3^++N2                ","N^++N2+N2=>N3^++N2                ",&
   "N2^++N2+N2=>N4^++N2               ","N4^++N=>N2+N2+N^+                 ","N4^++N2=>N2+N2+N2^+               ",&
   "N2(B3)=>N2(A3)                    ","N2(C3)=>N2(B3)                    ","N2(A3)=>N2                        ",&
   "N2(A'1)=>N2                       ","N2(V8)=>N2(V7)                    ","N2(V7)=>N2(V6)                    ",&
   "N2(V6)=>N2(V5)                    ","N2(V5)=>N2(V4)                    ","N2(V4)=>N2(V3)                    ",&
   "N2(V3)=>N2(V2)                    ","N2(V2)=>N2(V1)                    ","N2(V1)=>N2                        ",&
   "H2(A)=>H2                         ","H2(V3)=>H2(V2)                    ","H2(V2)=>H2(V1)                    ",&
   "H2(V1)=>H2                        ","N+NFE=>N2+FE                      ","H+HFE=>H2+FE                      "/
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
211 format(i3,1x,A34)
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
311 format(391x,51(1x,i9))
312 format(A3,1x,A34,1x,51(1x,A9))
313 format(i3,1x,A34,1x,51(1x,1pd9.2))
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
      write(ifile_unit,"(210(i3))",err=200) int(mrtm(i,:))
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
    write(ifile_unit,"(1x,A12,210(101x,i3.3))",err=500) "Time_s", ( i, i = 1, reactions_max )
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
      write(ifile_unit,"(211(1pe13.4))") densav(0,2), rrt_loc(:)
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
  reac_source_local(18,012) = + reac_rate_local(012) 
  reac_source_local(01,013) = - reac_rate_local(013) 
  reac_source_local(19,013) = + reac_rate_local(013) 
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
  reac_source_local(07,027) = + reac_rate_local(027) 
  reac_source_local(03,028) = - reac_rate_local(028) 
  reac_source_local(08,028) = + reac_rate_local(028) 
  reac_source_local(03,029) = - reac_rate_local(029) 
  reac_source_local(09,029) = + reac_rate_local(029) 
  reac_source_local(03,030) = - reac_rate_local(030) 
  reac_source_local(21,030) = + reac_rate_local(030) 
  reac_source_local(03,031) = - reac_rate_local(031) 
  reac_source_local(21,031) = + reac_rate_local(031) 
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
  reac_source_local(29,038) = + reac_rate_local(038) * 2.d0
  reac_source_local(03,039) = - reac_rate_local(039) 
  reac_source_local(29,039) = + reac_rate_local(039) * 2.d0
  reac_source_local(29,040) = - reac_rate_local(040) 
  reac_source_local(32,040) = + reac_rate_local(040) 
  reac_source_local(38,040) = + reac_rate_local(040) 
  reac_source_local(02,041) = - reac_rate_local(041) 
  reac_source_local(10,041) = + reac_rate_local(041) 
  reac_source_local(02,042) = - reac_rate_local(042) 
  reac_source_local(10,042) = + reac_rate_local(042) 
  reac_source_local(02,043) = - reac_rate_local(043) 
  reac_source_local(11,043) = + reac_rate_local(043) 
  reac_source_local(02,044) = - reac_rate_local(044) 
  reac_source_local(12,044) = + reac_rate_local(044) 
  reac_source_local(02,045) = - reac_rate_local(045) 
  reac_source_local(13,045) = + reac_rate_local(045) 
  reac_source_local(02,046) = - reac_rate_local(046) 
  reac_source_local(14,046) = + reac_rate_local(046) 
  reac_source_local(02,047) = - reac_rate_local(047) 
  reac_source_local(15,047) = + reac_rate_local(047) 
  reac_source_local(02,048) = - reac_rate_local(048) 
  reac_source_local(16,048) = + reac_rate_local(048) 
  reac_source_local(02,049) = - reac_rate_local(049) 
  reac_source_local(17,049) = + reac_rate_local(049) 
  reac_source_local(02,050) = - reac_rate_local(050) 
  reac_source_local(22,050) = + reac_rate_local(050) 
  reac_source_local(02,051) = - reac_rate_local(051) 
  reac_source_local(22,051) = + reac_rate_local(051) 
  reac_source_local(02,052) = - reac_rate_local(052) 
  reac_source_local(22,052) = + reac_rate_local(052) 
  reac_source_local(02,053) = - reac_rate_local(053) 
  reac_source_local(23,053) = + reac_rate_local(053) 
  reac_source_local(02,054) = - reac_rate_local(054) 
  reac_source_local(23,054) = + reac_rate_local(054) 
  reac_source_local(02,055) = - reac_rate_local(055) 
  reac_source_local(23,055) = + reac_rate_local(055) 
  reac_source_local(02,056) = - reac_rate_local(056) 
  reac_source_local(24,056) = + reac_rate_local(056) 
  reac_source_local(02,057) = - reac_rate_local(057) 
  reac_source_local(24,057) = + reac_rate_local(057) 
  reac_source_local(02,058) = - reac_rate_local(058) 
  reac_source_local(24,058) = + reac_rate_local(058) 
  reac_source_local(02,059) = - reac_rate_local(059) 
  reac_source_local(25,059) = + reac_rate_local(059) 
  reac_source_local(02,060) = - reac_rate_local(060) 
  reac_source_local(25,060) = + reac_rate_local(060) 
  reac_source_local(02,061) = - reac_rate_local(061) 
  reac_source_local(25,061) = + reac_rate_local(061) 
  reac_source_local(02,062) = - reac_rate_local(062) 
  reac_source_local(26,062) = + reac_rate_local(062) 
  reac_source_local(28,062) = + reac_rate_local(062) 
  reac_source_local(02,063) = - reac_rate_local(063) 
  reac_source_local(32,063) = + reac_rate_local(063) 
  reac_source_local(35,063) = + reac_rate_local(063) 
  reac_source_local(02,064) = - reac_rate_local(064) 
  reac_source_local(26,064) = + reac_rate_local(064) 
  reac_source_local(28,064) = + reac_rate_local(064) 
  reac_source_local(02,065) = - reac_rate_local(065) 
  reac_source_local(27,065) = + reac_rate_local(065) 
  reac_source_local(28,065) = + reac_rate_local(065) 
  reac_source_local(28,066) = - reac_rate_local(066) 
  reac_source_local(32,066) = + reac_rate_local(066) 
  reac_source_local(34,066) = + reac_rate_local(066) 
  reac_source_local(22,067) = + reac_rate_local(067) 
  reac_source_local(28,067) = - reac_rate_local(067) * 2.d0
  reac_source_local(22,068) = + reac_rate_local(068) 
  reac_source_local(28,068) = - reac_rate_local(068) * 2.d0
  reac_source_local(22,069) = + reac_rate_local(069) 
  reac_source_local(28,069) = - reac_rate_local(069) * 2.d0
  reac_source_local(22,070) = + reac_rate_local(070) 
  reac_source_local(28,070) = - reac_rate_local(070) * 2.d0
  reac_source_local(23,071) = + reac_rate_local(071) 
  reac_source_local(28,071) = - reac_rate_local(071) * 2.d0
  reac_source_local(23,072) = + reac_rate_local(072) 
  reac_source_local(28,072) = - reac_rate_local(072) * 2.d0
  reac_source_local(23,073) = + reac_rate_local(073) 
  reac_source_local(28,073) = - reac_rate_local(073) * 2.d0
  reac_source_local(23,074) = + reac_rate_local(074) 
  reac_source_local(28,074) = - reac_rate_local(074) * 2.d0
  reac_source_local(02,075) = + reac_rate_local(075) 
  reac_source_local(28,075) = - reac_rate_local(075) * 2.d0
  reac_source_local(02,076) = + reac_rate_local(076) 
  reac_source_local(28,076) = - reac_rate_local(076) * 2.d0
  reac_source_local(03,077) = + reac_rate_local(077) 
  reac_source_local(29,077) = - reac_rate_local(077) * 2.d0
  reac_source_local(03,078) = + reac_rate_local(078) 
  reac_source_local(29,078) = - reac_rate_local(078) * 2.d0
  reac_source_local(28,079) = - reac_rate_local(079) 
  reac_source_local(29,079) = - reac_rate_local(079) 
  reac_source_local(30,079) = + reac_rate_local(079) 
  reac_source_local(28,080) = - reac_rate_local(080) 
  reac_source_local(29,080) = - reac_rate_local(080) 
  reac_source_local(30,080) = + reac_rate_local(080) 
  reac_source_local(29,081) = - reac_rate_local(081) 
  reac_source_local(30,081) = - reac_rate_local(081) 
  reac_source_local(31,081) = + reac_rate_local(081) 
  reac_source_local(29,082) = - reac_rate_local(082) 
  reac_source_local(30,082) = - reac_rate_local(082) 
  reac_source_local(31,082) = + reac_rate_local(082) 
  reac_source_local(01,083) = + reac_rate_local(083) 
  reac_source_local(29,083) = - reac_rate_local(083) 
  reac_source_local(31,083) = - reac_rate_local(083) 
  reac_source_local(01,084) = + reac_rate_local(084) 
  reac_source_local(29,084) = - reac_rate_local(084) 
  reac_source_local(31,084) = - reac_rate_local(084) 
  reac_source_local(01,085) = + reac_rate_local(085) 
  reac_source_local(03,085) = - reac_rate_local(085) 
  reac_source_local(30,085) = - reac_rate_local(085) 
  reac_source_local(01,086) = + reac_rate_local(086) 
  reac_source_local(03,086) = - reac_rate_local(086) 
  reac_source_local(30,086) = - reac_rate_local(086) 
  reac_source_local(03,087) = - reac_rate_local(087) 
  reac_source_local(28,087) = - reac_rate_local(087) 
  reac_source_local(31,087) = + reac_rate_local(087) 
  reac_source_local(03,088) = - reac_rate_local(088) 
  reac_source_local(28,088) = - reac_rate_local(088) 
  reac_source_local(31,088) = + reac_rate_local(088) 
  reac_source_local(29,089) = + reac_rate_local(089) * 2.d0
  reac_source_local(32,089) = - reac_rate_local(089) 
  reac_source_local(39,089) = - reac_rate_local(089) 
  reac_source_local(29,090) = + reac_rate_local(090) * 3.d0
  reac_source_local(32,090) = - reac_rate_local(090) 
  reac_source_local(40,090) = - reac_rate_local(090) 
  reac_source_local(03,091) = + reac_rate_local(091) 
  reac_source_local(29,091) = + reac_rate_local(091) 
  reac_source_local(32,091) = - reac_rate_local(091) 
  reac_source_local(40,091) = - reac_rate_local(091) 
  reac_source_local(28,092) = + reac_rate_local(092) * 2.d0
  reac_source_local(32,092) = - reac_rate_local(092) 
  reac_source_local(35,092) = - reac_rate_local(092) 
  reac_source_local(26,093) = + reac_rate_local(093) 
  reac_source_local(28,093) = + reac_rate_local(093) 
  reac_source_local(32,093) = - reac_rate_local(093) 
  reac_source_local(35,093) = - reac_rate_local(093) 
  reac_source_local(27,094) = + reac_rate_local(094) 
  reac_source_local(28,094) = + reac_rate_local(094) 
  reac_source_local(32,094) = - reac_rate_local(094) 
  reac_source_local(35,094) = - reac_rate_local(094) 
  reac_source_local(02,095) = + reac_rate_local(095) 
  reac_source_local(28,095) = + reac_rate_local(095) 
  reac_source_local(32,095) = - reac_rate_local(095) 
  reac_source_local(36,095) = - reac_rate_local(095) 
  reac_source_local(02,096) = + reac_rate_local(096) * 2.d0
  reac_source_local(32,096) = - reac_rate_local(096) 
  reac_source_local(37,096) = - reac_rate_local(096) 
  reac_source_local(02,097) = + reac_rate_local(097) 
  reac_source_local(29,097) = + reac_rate_local(097) 
  reac_source_local(32,097) = - reac_rate_local(097) 
  reac_source_local(42,097) = - reac_rate_local(097) 
  reac_source_local(28,098) = + reac_rate_local(098) 
  reac_source_local(32,098) = - reac_rate_local(098) 
  reac_source_local(34,098) = - reac_rate_local(098) 
  reac_source_local(29,099) = + reac_rate_local(099) 
  reac_source_local(32,099) = - reac_rate_local(099) 
  reac_source_local(38,099) = - reac_rate_local(099) 
  reac_source_local(28,100) = + reac_rate_local(100) 
  reac_source_local(29,100) = + reac_rate_local(100) 
  reac_source_local(32,100) = - reac_rate_local(100) 
  reac_source_local(41,100) = - reac_rate_local(100) 
  reac_source_local(29,101) = + reac_rate_local(101) 
  reac_source_local(30,101) = + reac_rate_local(101) 
  reac_source_local(32,101) = - reac_rate_local(101) 
  reac_source_local(43,101) = - reac_rate_local(101) 
  reac_source_local(28,102) = + reac_rate_local(102) 
  reac_source_local(29,102) = + reac_rate_local(102) * 2.d0
  reac_source_local(32,102) = - reac_rate_local(102) 
  reac_source_local(43,102) = - reac_rate_local(102) 
  reac_source_local(29,103) = + reac_rate_local(103) * 2.d0
  reac_source_local(30,103) = + reac_rate_local(103) 
  reac_source_local(32,103) = - reac_rate_local(103) 
  reac_source_local(44,103) = - reac_rate_local(103) 
  reac_source_local(29,104) = + reac_rate_local(104) 
  reac_source_local(31,104) = + reac_rate_local(104) 
  reac_source_local(32,104) = - reac_rate_local(104) 
  reac_source_local(44,104) = - reac_rate_local(104) 
  reac_source_local(03,105) = + reac_rate_local(105) 
  reac_source_local(31,105) = + reac_rate_local(105) 
  reac_source_local(32,105) = - reac_rate_local(105) 
  reac_source_local(45,105) = - reac_rate_local(105) 
  reac_source_local(29,106) = + reac_rate_local(106) * 2.d0
  reac_source_local(31,106) = + reac_rate_local(106) 
  reac_source_local(32,106) = - reac_rate_local(106) 
  reac_source_local(45,106) = - reac_rate_local(106) 
  reac_source_local(01,107) = + reac_rate_local(107) 
  reac_source_local(29,107) = + reac_rate_local(107) 
  reac_source_local(32,107) = - reac_rate_local(107) 
  reac_source_local(45,107) = - reac_rate_local(107) 
  reac_source_local(28,108) = + reac_rate_local(108) 
  reac_source_local(30,108) = + reac_rate_local(108) 
  reac_source_local(32,108) = - reac_rate_local(108) 
  reac_source_local(42,108) = - reac_rate_local(108) 
  reac_source_local(29,109) = + reac_rate_local(109) 
  reac_source_local(32,109) = - reac_rate_local(109) 
  reac_source_local(38,109) = - reac_rate_local(109) 
  reac_source_local(28,110) = + reac_rate_local(110) 
  reac_source_local(32,110) = - reac_rate_local(110) 
  reac_source_local(34,110) = - reac_rate_local(110) 
  reac_source_local(02,111) = + reac_rate_local(111) 
  reac_source_local(32,111) = - reac_rate_local(111) 
  reac_source_local(35,111) = - reac_rate_local(111) 
  reac_source_local(03,112) = + reac_rate_local(112) 
  reac_source_local(32,112) = - reac_rate_local(112) 
  reac_source_local(39,112) = - reac_rate_local(112) 
  reac_source_local(23,113) = + reac_rate_local(113) 
  reac_source_local(28,113) = + reac_rate_local(113) 
  reac_source_local(32,113) = - reac_rate_local(113) 
  reac_source_local(36,113) = - reac_rate_local(113) 
  reac_source_local(22,114) = + reac_rate_local(114) 
  reac_source_local(28,114) = + reac_rate_local(114) 
  reac_source_local(32,114) = - reac_rate_local(114) 
  reac_source_local(36,114) = - reac_rate_local(114) 
  reac_source_local(28,115) = + reac_rate_local(115) 
  reac_source_local(32,115) = - reac_rate_local(115) 
  reac_source_local(34,115) = - reac_rate_local(115) 
  reac_source_local(23,116) = + reac_rate_local(116) 
  reac_source_local(32,116) = - reac_rate_local(116) 
  reac_source_local(35,116) = - reac_rate_local(116) 
  reac_source_local(28,117) = + reac_rate_local(117) 
  reac_source_local(29,117) = + reac_rate_local(117) 
  reac_source_local(32,117) = - reac_rate_local(117) 
  reac_source_local(41,117) = - reac_rate_local(117) 
  reac_source_local(29,118) = + reac_rate_local(118) 
  reac_source_local(30,118) = + reac_rate_local(118) 
  reac_source_local(32,118) = - reac_rate_local(118) 
  reac_source_local(43,118) = - reac_rate_local(118) 
  reac_source_local(28,119) = + reac_rate_local(119) 
  reac_source_local(29,119) = + reac_rate_local(119) * 2.d0
  reac_source_local(32,119) = - reac_rate_local(119) 
  reac_source_local(43,119) = - reac_rate_local(119) 
  reac_source_local(29,120) = + reac_rate_local(120) * 2.d0
  reac_source_local(30,120) = + reac_rate_local(120) 
  reac_source_local(32,120) = - reac_rate_local(120) 
  reac_source_local(44,120) = - reac_rate_local(120) 
  reac_source_local(29,121) = + reac_rate_local(121) 
  reac_source_local(31,121) = + reac_rate_local(121) 
  reac_source_local(32,121) = - reac_rate_local(121) 
  reac_source_local(44,121) = - reac_rate_local(121) 
  reac_source_local(01,122) = + reac_rate_local(122) 
  reac_source_local(29,122) = + reac_rate_local(122) 
  reac_source_local(32,122) = - reac_rate_local(122) 
  reac_source_local(45,122) = - reac_rate_local(122) 
  reac_source_local(29,123) = + reac_rate_local(123) * 2.d0
  reac_source_local(31,123) = + reac_rate_local(123) 
  reac_source_local(32,123) = - reac_rate_local(123) 
  reac_source_local(45,123) = - reac_rate_local(123) 
  reac_source_local(02,124) = + reac_rate_local(124) 
  reac_source_local(29,124) = + reac_rate_local(124) 
  reac_source_local(32,124) = - reac_rate_local(124) 
  reac_source_local(42,124) = - reac_rate_local(124) 
  reac_source_local(02,125) = + reac_rate_local(125) 
  reac_source_local(28,125) = - reac_rate_local(125) 
  reac_source_local(29,125) = + reac_rate_local(125) 
  reac_source_local(30,125) = - reac_rate_local(125) 
  reac_source_local(03,126) = + reac_rate_local(126) 
  reac_source_local(28,126) = + reac_rate_local(126) 
  reac_source_local(29,126) = - reac_rate_local(126) 
  reac_source_local(30,126) = - reac_rate_local(126) 
  reac_source_local(02,127) = + reac_rate_local(127) 
  reac_source_local(03,127) = + reac_rate_local(127) 
  reac_source_local(30,127) = - reac_rate_local(127) * 2.d0
  reac_source_local(28,128) = + reac_rate_local(128) 
  reac_source_local(30,128) = - reac_rate_local(128) * 2.d0
  reac_source_local(31,128) = + reac_rate_local(128) 
  reac_source_local(02,129) = + reac_rate_local(129) 
  reac_source_local(29,129) = + reac_rate_local(129) * 2.d0
  reac_source_local(30,129) = - reac_rate_local(129) * 2.d0
  reac_source_local(03,130) = + reac_rate_local(130) 
  reac_source_local(29,130) = - reac_rate_local(130) 
  reac_source_local(30,130) = + reac_rate_local(130) 
  reac_source_local(31,130) = - reac_rate_local(130) 
  reac_source_local(02,131) = + reac_rate_local(131) 
  reac_source_local(28,131) = - reac_rate_local(131) 
  reac_source_local(29,131) = + reac_rate_local(131) * 2.d0
  reac_source_local(31,131) = - reac_rate_local(131) 
  reac_source_local(02,132) = + reac_rate_local(132) 
  reac_source_local(03,132) = + reac_rate_local(132) 
  reac_source_local(28,132) = - reac_rate_local(132) 
  reac_source_local(31,132) = - reac_rate_local(132) 
  reac_source_local(01,133) = + reac_rate_local(133) 
  reac_source_local(28,133) = + reac_rate_local(133) 
  reac_source_local(30,133) = - reac_rate_local(133) 
  reac_source_local(31,133) = - reac_rate_local(133) 
  reac_source_local(01,134) = + reac_rate_local(134) 
  reac_source_local(03,134) = - reac_rate_local(134) 
  reac_source_local(29,134) = + reac_rate_local(134) 
  reac_source_local(31,134) = - reac_rate_local(134) 
  reac_source_local(01,135) = - reac_rate_local(135) 
  reac_source_local(03,135) = + reac_rate_local(135) 
  reac_source_local(29,135) = - reac_rate_local(135) 
  reac_source_local(31,135) = + reac_rate_local(135) 
  reac_source_local(01,136) = + reac_rate_local(136) 
  reac_source_local(30,136) = + reac_rate_local(136) 
  reac_source_local(31,136) = - reac_rate_local(136) * 2.d0
  reac_source_local(01,137) = - reac_rate_local(137) 
  reac_source_local(29,137) = + reac_rate_local(137) 
  reac_source_local(31,137) = + reac_rate_local(137) 
  reac_source_local(01,138) = - reac_rate_local(138) 
  reac_source_local(03,138) = + reac_rate_local(138) 
  reac_source_local(30,138) = + reac_rate_local(138) 
  reac_source_local(01,139) = - reac_rate_local(139) 
  reac_source_local(03,139) = + reac_rate_local(139) 
  reac_source_local(29,139) = - reac_rate_local(139) 
  reac_source_local(31,139) = + reac_rate_local(139) 
  reac_source_local(03,140) = - reac_rate_local(140) 
  reac_source_local(28,140) = - reac_rate_local(140) 
  reac_source_local(29,140) = + reac_rate_local(140) 
  reac_source_local(30,140) = + reac_rate_local(140) 
  reac_source_local(02,141) = - reac_rate_local(141) 
  reac_source_local(28,141) = + reac_rate_local(141) 
  reac_source_local(29,141) = - reac_rate_local(141) 
  reac_source_local(30,141) = + reac_rate_local(141) 
  reac_source_local(03,142) = - reac_rate_local(142) 
  reac_source_local(29,142) = + reac_rate_local(142) 
  reac_source_local(30,142) = - reac_rate_local(142) 
  reac_source_local(31,142) = + reac_rate_local(142) 
  reac_source_local(01,143) = - reac_rate_local(143) 
  reac_source_local(30,143) = - reac_rate_local(143) 
  reac_source_local(31,143) = + reac_rate_local(143) * 2.d0
  reac_source_local(28,144) = - reac_rate_local(144) 
  reac_source_local(30,144) = + reac_rate_local(144) * 2.d0
  reac_source_local(31,144) = - reac_rate_local(144) 
  reac_source_local(01,145) = - reac_rate_local(145) 
  reac_source_local(02,145) = + reac_rate_local(145) 
  reac_source_local(04,145) = + reac_rate_local(145) 
  reac_source_local(10,145) = - reac_rate_local(145) 
  reac_source_local(01,146) = - reac_rate_local(146) 
  reac_source_local(02,146) = + reac_rate_local(146) 
  reac_source_local(04,146) = + reac_rate_local(146) 
  reac_source_local(11,146) = - reac_rate_local(146) 
  reac_source_local(01,147) = - reac_rate_local(147) 
  reac_source_local(02,147) = + reac_rate_local(147) 
  reac_source_local(04,147) = + reac_rate_local(147) 
  reac_source_local(12,147) = - reac_rate_local(147) 
  reac_source_local(01,148) = - reac_rate_local(148) 
  reac_source_local(02,148) = + reac_rate_local(148) 
  reac_source_local(04,148) = + reac_rate_local(148) 
  reac_source_local(13,148) = - reac_rate_local(148) 
  reac_source_local(01,149) = - reac_rate_local(149) 
  reac_source_local(02,149) = + reac_rate_local(149) 
  reac_source_local(04,149) = + reac_rate_local(149) 
  reac_source_local(14,149) = - reac_rate_local(149) 
  reac_source_local(01,150) = - reac_rate_local(150) 
  reac_source_local(02,150) = + reac_rate_local(150) 
  reac_source_local(04,150) = + reac_rate_local(150) 
  reac_source_local(15,150) = - reac_rate_local(150) 
  reac_source_local(01,151) = - reac_rate_local(151) 
  reac_source_local(02,151) = + reac_rate_local(151) 
  reac_source_local(04,151) = + reac_rate_local(151) 
  reac_source_local(16,151) = - reac_rate_local(151) 
  reac_source_local(01,152) = - reac_rate_local(152) 
  reac_source_local(02,152) = + reac_rate_local(152) 
  reac_source_local(04,152) = + reac_rate_local(152) 
  reac_source_local(17,152) = - reac_rate_local(152) 
  reac_source_local(01,153) = - reac_rate_local(153) 
  reac_source_local(02,153) = + reac_rate_local(153) 
  reac_source_local(22,153) = - reac_rate_local(153) 
  reac_source_local(29,153) = + reac_rate_local(153) 
  reac_source_local(31,153) = + reac_rate_local(153) 
  reac_source_local(23,154) = + reac_rate_local(154) 
  reac_source_local(24,154) = - reac_rate_local(154) 
  reac_source_local(24,155) = - reac_rate_local(155) 
  reac_source_local(25,155) = + reac_rate_local(155) 
  reac_source_local(22,156) = + reac_rate_local(156) 
  reac_source_local(23,156) = - reac_rate_local(156) 
  reac_source_local(22,157) = + reac_rate_local(157) 
  reac_source_local(23,157) = - reac_rate_local(157) 
  reac_source_local(22,158) = + reac_rate_local(158) 
  reac_source_local(23,158) = - reac_rate_local(158) 
  reac_source_local(02,159) = - reac_rate_local(159) 
  reac_source_local(15,159) = + reac_rate_local(159) 
  reac_source_local(22,159) = + reac_rate_local(159) 
  reac_source_local(23,159) = - reac_rate_local(159) 
  reac_source_local(10,160) = - reac_rate_local(160) 
  reac_source_local(16,160) = + reac_rate_local(160) 
  reac_source_local(22,160) = + reac_rate_local(160) 
  reac_source_local(23,160) = - reac_rate_local(160) 
  reac_source_local(11,161) = - reac_rate_local(161) 
  reac_source_local(17,161) = + reac_rate_local(161) 
  reac_source_local(22,161) = + reac_rate_local(161) 
  reac_source_local(23,161) = - reac_rate_local(161) 
  reac_source_local(02,162) = - reac_rate_local(162) 
  reac_source_local(22,162) = + reac_rate_local(162) 
  reac_source_local(23,162) = + reac_rate_local(162) 
  reac_source_local(25,162) = - reac_rate_local(162) 
  reac_source_local(26,163) = - reac_rate_local(163) 
  reac_source_local(28,163) = + reac_rate_local(163) 
  reac_source_local(03,164) = - reac_rate_local(164) 
  reac_source_local(26,164) = - reac_rate_local(164) 
  reac_source_local(29,164) = + reac_rate_local(164) 
  reac_source_local(30,164) = + reac_rate_local(164) 
  reac_source_local(01,165) = - reac_rate_local(165) 
  reac_source_local(26,165) = - reac_rate_local(165) 
  reac_source_local(30,165) = + reac_rate_local(165) 
  reac_source_local(31,165) = + reac_rate_local(165) 
  reac_source_local(27,166) = - reac_rate_local(166) 
  reac_source_local(28,166) = + reac_rate_local(166) 
  reac_source_local(26,167) = + reac_rate_local(167) 
  reac_source_local(27,167) = - reac_rate_local(167) 
  reac_source_local(03,168) = - reac_rate_local(168) 
  reac_source_local(27,168) = - reac_rate_local(168) 
  reac_source_local(29,168) = + reac_rate_local(168) 
  reac_source_local(30,168) = + reac_rate_local(168) 
  reac_source_local(26,169) = + reac_rate_local(169) 
  reac_source_local(27,169) = - reac_rate_local(169) 
  reac_source_local(26,170) = - reac_rate_local(170) 
  reac_source_local(28,170) = + reac_rate_local(170) 
  reac_source_local(27,171) = - reac_rate_local(171) 
  reac_source_local(28,171) = + reac_rate_local(171) 
  reac_source_local(29,172) = + reac_rate_local(172) * 3.d0
  reac_source_local(33,172) = - reac_rate_local(172) 
  reac_source_local(39,172) = - reac_rate_local(172) 
  reac_source_local(03,173) = + reac_rate_local(173) 
  reac_source_local(29,173) = + reac_rate_local(173) * 2.d0
  reac_source_local(33,173) = - reac_rate_local(173) 
  reac_source_local(40,173) = - reac_rate_local(173) 
  reac_source_local(02,174) = + reac_rate_local(174) 
  reac_source_local(29,174) = + reac_rate_local(174) 
  reac_source_local(33,174) = - reac_rate_local(174) 
  reac_source_local(35,174) = - reac_rate_local(174) 
  reac_source_local(02,175) = + reac_rate_local(175) * 2.d0
  reac_source_local(29,175) = + reac_rate_local(175) 
  reac_source_local(33,175) = - reac_rate_local(175) 
  reac_source_local(37,175) = - reac_rate_local(175) 
  reac_source_local(02,176) = + reac_rate_local(176) 
  reac_source_local(03,176) = + reac_rate_local(176) 
  reac_source_local(33,176) = - reac_rate_local(176) 
  reac_source_local(42,176) = - reac_rate_local(176) 
  reac_source_local(03,177) = - reac_rate_local(177) 
  reac_source_local(29,177) = + reac_rate_local(177) 
  reac_source_local(39,177) = - reac_rate_local(177) 
  reac_source_local(40,177) = + reac_rate_local(177) 
  reac_source_local(01,178) = - reac_rate_local(178) 
  reac_source_local(03,178) = + reac_rate_local(178) 
  reac_source_local(34,178) = - reac_rate_local(178) 
  reac_source_local(42,178) = + reac_rate_local(178) 
  reac_source_local(03,179) = - reac_rate_local(179) 
  reac_source_local(29,179) = + reac_rate_local(179) 
  reac_source_local(35,179) = - reac_rate_local(179) 
  reac_source_local(42,179) = + reac_rate_local(179) 
  reac_source_local(02,180) = - reac_rate_local(180) 
  reac_source_local(29,180) = + reac_rate_local(180) 
  reac_source_local(39,180) = - reac_rate_local(180) 
  reac_source_local(42,180) = + reac_rate_local(180) 
  reac_source_local(02,181) = - reac_rate_local(181) 
  reac_source_local(28,181) = + reac_rate_local(181) 
  reac_source_local(41,181) = - reac_rate_local(181) 
  reac_source_local(42,181) = + reac_rate_local(181) 
  reac_source_local(01,182) = - reac_rate_local(182) 
  reac_source_local(02,182) = + reac_rate_local(182) 
  reac_source_local(42,182) = - reac_rate_local(182) 
  reac_source_local(45,182) = + reac_rate_local(182) 
  reac_source_local(01,183) = - reac_rate_local(183) 
  reac_source_local(28,183) = + reac_rate_local(183) 
  reac_source_local(41,183) = - reac_rate_local(183) 
  reac_source_local(45,183) = + reac_rate_local(183) 
  reac_source_local(01,184) = - reac_rate_local(184) 
  reac_source_local(30,184) = + reac_rate_local(184) 
  reac_source_local(43,184) = - reac_rate_local(184) 
  reac_source_local(45,184) = + reac_rate_local(184) 
  reac_source_local(01,185) = - reac_rate_local(185) 
  reac_source_local(31,185) = + reac_rate_local(185) 
  reac_source_local(44,185) = - reac_rate_local(185) 
  reac_source_local(45,185) = + reac_rate_local(185) 
  reac_source_local(22,186) = - reac_rate_local(186) 
  reac_source_local(28,186) = + reac_rate_local(186) 
  reac_source_local(35,186) = - reac_rate_local(186) 
  reac_source_local(36,186) = + reac_rate_local(186) 
  reac_source_local(02,187) = + reac_rate_local(187) 
  reac_source_local(28,187) = - reac_rate_local(187) 
  reac_source_local(35,187) = + reac_rate_local(187) 
  reac_source_local(36,187) = - reac_rate_local(187) 
  reac_source_local(28,188) = - reac_rate_local(188) 
  reac_source_local(35,188) = - reac_rate_local(188) 
  reac_source_local(36,188) = + reac_rate_local(188) 
  reac_source_local(02,189) = - reac_rate_local(189) 
  reac_source_local(34,189) = - reac_rate_local(189) 
  reac_source_local(36,189) = + reac_rate_local(189) 
  reac_source_local(02,190) = - reac_rate_local(190) 
  reac_source_local(35,190) = - reac_rate_local(190) 
  reac_source_local(37,190) = + reac_rate_local(190) 
  reac_source_local(02,191) = + reac_rate_local(191) * 2.d0
  reac_source_local(28,191) = - reac_rate_local(191) 
  reac_source_local(34,191) = + reac_rate_local(191) 
  reac_source_local(37,191) = - reac_rate_local(191) 
  reac_source_local(02,192) = + reac_rate_local(192) 
  reac_source_local(35,192) = + reac_rate_local(192) 
  reac_source_local(37,192) = - reac_rate_local(192) 
  reac_source_local(22,193) = + reac_rate_local(193) 
  reac_source_local(23,193) = - reac_rate_local(193) 
  reac_source_local(23,194) = + reac_rate_local(194) 
  reac_source_local(25,194) = - reac_rate_local(194) 
  reac_source_local(02,195) = + reac_rate_local(195) 
  reac_source_local(22,195) = - reac_rate_local(195) 
  reac_source_local(02,196) = + reac_rate_local(196) 
  reac_source_local(24,196) = - reac_rate_local(196) 
  reac_source_local(16,197) = + reac_rate_local(197) 
  reac_source_local(17,197) = - reac_rate_local(197) 
  reac_source_local(15,198) = + reac_rate_local(198) 
  reac_source_local(16,198) = - reac_rate_local(198) 
  reac_source_local(14,199) = + reac_rate_local(199) 
  reac_source_local(15,199) = - reac_rate_local(199) 
  reac_source_local(13,200) = + reac_rate_local(200) 
  reac_source_local(14,200) = - reac_rate_local(200) 
  reac_source_local(12,201) = + reac_rate_local(201) 
  reac_source_local(13,201) = - reac_rate_local(201) 
  reac_source_local(11,202) = + reac_rate_local(202) 
  reac_source_local(12,202) = - reac_rate_local(202) 
  reac_source_local(10,203) = + reac_rate_local(203) 
  reac_source_local(11,203) = - reac_rate_local(203) 
  reac_source_local(02,204) = + reac_rate_local(204) 
  reac_source_local(10,204) = - reac_rate_local(204) 
  reac_source_local(03,205) = + reac_rate_local(205) 
  reac_source_local(21,205) = - reac_rate_local(205) 
  reac_source_local(08,206) = + reac_rate_local(206) 
  reac_source_local(09,206) = - reac_rate_local(206) 
  reac_source_local(07,207) = + reac_rate_local(207) 
  reac_source_local(08,207) = - reac_rate_local(207) 
  reac_source_local(03,208) = + reac_rate_local(208) 
  reac_source_local(07,208) = - reac_rate_local(208) 
  reac_source_local(02,209) = + reac_rate_local(209) 
  reac_source_local(28,209) = - reac_rate_local(209) 
  reac_source_local(49,209) = - reac_rate_local(209) 
  reac_source_local(51,209) = + reac_rate_local(209) 
  reac_source_local(03,210) = + reac_rate_local(210) 
  reac_source_local(29,210) = - reac_rate_local(210) 
  reac_source_local(50,210) = - reac_rate_local(210) 
  reac_source_local(51,210) = + reac_rate_local(210) 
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
  rrt(040) = rrt(040) * density(29) * density(32) 
  rrt(041) = rrt(041) * density(02) * density(32) 
  rrt(042) = rrt(042) * density(02) * density(32) 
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
  rrt(066) = rrt(066) * density(28) * density(32) 
  rrt(067) = rrt(067) * density(02) * density(28)**2 
  rrt(068) = rrt(068) * density(03) * density(28)**2 
  rrt(069) = rrt(069) * density(28)**3 
  rrt(070) = rrt(070) * density(28)**2 * density(29) 
  rrt(071) = rrt(071) * density(02) * density(28)**2 
  rrt(072) = rrt(072) * density(03) * density(28)**2 
  rrt(073) = rrt(073) * density(28)**3 
  rrt(074) = rrt(074) * density(28)**2 * density(29) 
  rrt(075) = rrt(075) * density(02) * density(28)**2 
  rrt(076) = rrt(076) * density(03) * density(28)**2 
  rrt(077) = rrt(077) * density(03) * density(29)**2 
  rrt(078) = rrt(078) * density(02) * density(29)**2 
  rrt(079) = rrt(079) * density(02) * density(28) * density(29) 
  rrt(080) = rrt(080) * density(03) * density(28) * density(29) 
  rrt(081) = rrt(081) * density(02) * density(29) * density(30) 
  rrt(082) = rrt(082) * density(03) * density(29) * density(30) 
  rrt(083) = rrt(083) * density(02) * density(29) * density(31) 
  rrt(084) = rrt(084) * density(03) * density(29) * density(31) 
  rrt(085) = rrt(085) * density(02) * density(03) * density(30) 
  rrt(086) = rrt(086) * density(03)**2 * density(30) 
  rrt(087) = rrt(087) * density(02) * density(03) * density(28) 
  rrt(088) = rrt(088) * density(03)**2 * density(28) 
  rrt(089) = rrt(089) * density(32) * density(39) 
  rrt(090) = rrt(090) * density(32) * density(40) 
  rrt(091) = rrt(091) * density(32) * density(40) 
  rrt(092) = rrt(092) * density(32) * density(35) 
  rrt(093) = rrt(093) * density(32) * density(35) 
  rrt(094) = rrt(094) * density(32) * density(35) 
  rrt(095) = rrt(095) * density(32) * density(36) 
  rrt(096) = rrt(096) * density(32) * density(37) 
  rrt(097) = rrt(097) * density(32) * density(42) 
  rrt(098) = rrt(098) * density(32) * density(34) 
  rrt(099) = rrt(099) * density(32) * density(38) 
  rrt(100) = rrt(100) * density(32) * density(41) 
  rrt(101) = rrt(101) * density(32) * density(43) 
  rrt(102) = rrt(102) * density(32) * density(43) 
  rrt(103) = rrt(103) * density(32) * density(44) 
  rrt(104) = rrt(104) * density(32) * density(44) 
  rrt(105) = rrt(105) * density(32) * density(45) 
  rrt(106) = rrt(106) * density(32) * density(45) 
  rrt(107) = rrt(107) * density(32) * density(45) 
  rrt(108) = rrt(108) * density(32) * density(42) 
  rrt(109) = rrt(109) * density(32)**2 * density(38) 
  rrt(110) = rrt(110) * density(32)**2 * density(34) 
  rrt(111) = rrt(111) * density(32)**2 * density(35) 
  rrt(112) = rrt(112) * density(32)**2 * density(39) 
  rrt(113) = rrt(113) * density(32) * density(36) 
  rrt(114) = rrt(114) * density(32) * density(36) 
  rrt(115) = rrt(115) * density(02) * density(32) * density(34) 
  rrt(116) = rrt(116) * density(02) * density(32) * density(35) 
  rrt(117) = rrt(117) * density(32) * density(41) 
  rrt(118) = rrt(118) * density(32) * density(43) 
  rrt(119) = rrt(119) * density(32) * density(43) 
  rrt(120) = rrt(120) * density(32) * density(44) 
  rrt(121) = rrt(121) * density(32) * density(44) 
  rrt(122) = rrt(122) * density(32) * density(45) 
  rrt(123) = rrt(123) * density(32) * density(45) 
  rrt(124) = rrt(124) * density(32) * density(42) 
  rrt(125) = rrt(125) * density(28) * density(30) 
  rrt(126) = rrt(126) * density(29) * density(30) 
  rrt(127) = rrt(127) * density(30)**2 
  rrt(128) = rrt(128) * density(30)**2 
  rrt(129) = rrt(129) * density(30)**2 
  rrt(130) = rrt(130) * density(29) * density(31) 
  rrt(131) = rrt(131) * density(28) * density(31) 
  rrt(132) = rrt(132) * density(28) * density(31) 
  rrt(133) = rrt(133) * density(30) * density(31) 
  rrt(134) = rrt(134) * density(03) * density(31) 
  rrt(135) = rrt(135) * density(01) * density(29) 
  rrt(136) = rrt(136) * density(31)**2 
  rrt(137) = rrt(137) * density(01) 
  rrt(138) = rrt(138) * density(01) 
  rrt(139) = rrt(139) * density(01) * density(29) 
  rrt(140) = rrt(140) * density(03) * density(28) 
  rrt(141) = rrt(141) * density(02) * density(29) 
  rrt(142) = rrt(142) * density(03) * density(30) 
  rrt(143) = rrt(143) * density(01) * density(30) 
  rrt(144) = rrt(144) * density(28) * density(31) 
  rrt(145) = rrt(145) * density(01) * density(10) 
  rrt(146) = rrt(146) * density(01) * density(11) 
  rrt(147) = rrt(147) * density(01) * density(12) 
  rrt(148) = rrt(148) * density(01) * density(13) 
  rrt(149) = rrt(149) * density(01) * density(14) 
  rrt(150) = rrt(150) * density(01) * density(15) 
  rrt(151) = rrt(151) * density(01) * density(16) 
  rrt(152) = rrt(152) * density(01) * density(17) 
  rrt(153) = rrt(153) * density(01) * density(22) 
  rrt(154) = rrt(154) * density(02) * density(24) 
  rrt(155) = rrt(155) * density(02) * density(24) 
  rrt(156) = rrt(156) * density(03) * density(23) 
  rrt(157) = rrt(157) * density(02) * density(23) 
  rrt(158) = rrt(158) * density(23) * density(28) 
  rrt(159) = rrt(159) * density(02) * density(23) 
  rrt(160) = rrt(160) * density(10) * density(23) 
  rrt(161) = rrt(161) * density(11) * density(23) 
  rrt(162) = rrt(162) * density(02) * density(25) 
  rrt(163) = rrt(163) * density(02) * density(26) 
  rrt(164) = rrt(164) * density(03) * density(26) 
  rrt(165) = rrt(165) * density(01) * density(26) 
  rrt(166) = rrt(166) * density(02) * density(27) 
  rrt(167) = rrt(167) * density(27) * density(28) 
  rrt(168) = rrt(168) * density(03) * density(27) 
  rrt(169) = rrt(169) * density(27) 
  rrt(170) = rrt(170) * density(26) 
  rrt(171) = rrt(171) * density(27) 
  rrt(172) = rrt(172) * density(33) * density(39) 
  rrt(173) = rrt(173) * density(33) * density(40) 
  rrt(174) = rrt(174) * density(33) * density(35) 
  rrt(175) = rrt(175) * density(33) * density(37) 
  rrt(176) = rrt(176) * density(33) * density(42) 
  rrt(177) = rrt(177) * density(03) * density(39) 
  rrt(178) = rrt(178) * density(01) * density(34) 
  rrt(179) = rrt(179) * density(03) * density(35) 
  rrt(180) = rrt(180) * density(02) * density(39) 
  rrt(181) = rrt(181) * density(02) * density(41) 
  rrt(182) = rrt(182) * density(01) * density(42) 
  rrt(183) = rrt(183) * density(01) * density(41) 
  rrt(184) = rrt(184) * density(01) * density(43) 
  rrt(185) = rrt(185) * density(01) * density(44) 
  rrt(186) = rrt(186) * density(22) * density(35) 
  rrt(187) = rrt(187) * density(28) * density(36) 
  rrt(188) = rrt(188) * density(02) * density(28) * density(35) 
  rrt(189) = rrt(189) * density(02)**2 * density(34) 
  rrt(190) = rrt(190) * density(02)**2 * density(35) 
  rrt(191) = rrt(191) * density(28) * density(37) 
  rrt(192) = rrt(192) * density(02) * density(37) 
  rrt(193) = rrt(193) * density(23) 
  rrt(194) = rrt(194) * density(25) 
  rrt(195) = rrt(195) * density(22) 
  rrt(196) = rrt(196) * density(24) 
  rrt(197) = rrt(197) * density(17) 
  rrt(198) = rrt(198) * density(16) 
  rrt(199) = rrt(199) * density(15) 
  rrt(200) = rrt(200) * density(14) 
  rrt(201) = rrt(201) * density(13) 
  rrt(202) = rrt(202) * density(12) 
  rrt(203) = rrt(203) * density(11) 
  rrt(204) = rrt(204) * density(10) 
  rrt(205) = rrt(205) * density(21) 
  rrt(206) = rrt(206) * density(09) 
  rrt(207) = rrt(207) * density(08) 
  rrt(208) = rrt(208) * density(07) 
  rrt(209) = rrt(209) * density(28) * density(49) 
  rrt(210) = rrt(210) * density(29) * density(50) 
  ydot(01) = -rrt(001)-rrt(002)-rrt(003)-rrt(004)-rrt(005)-rrt(006)-rrt(007)-rrt(008)-rrt(009)-rrt(010)-rrt(011)-rrt(012)-rrt(013)&
             +rrt(083)+rrt(084)+rrt(085)+rrt(086)+rrt(107)+rrt(122)+rrt(133)+rrt(134)-rrt(135)+rrt(136)-rrt(137)-rrt(138)-rrt(139)&
             -rrt(143)-rrt(145)-rrt(146)-rrt(147)-rrt(148)-rrt(149)-rrt(150)-rrt(151)-rrt(152)-rrt(153)-rrt(165)-rrt(178)-rrt(182)&
             -rrt(183)-rrt(184)-rrt(185) 
  ydot(02) = -rrt(041)-rrt(042)-rrt(043)-rrt(044)-rrt(045)-rrt(046)-rrt(047)-rrt(048)-rrt(049)-rrt(050)-rrt(051)-rrt(052)-rrt(053)&
             -rrt(054)-rrt(055)-rrt(056)-rrt(057)-rrt(058)-rrt(059)-rrt(060)-rrt(061)-rrt(062)-rrt(063)-rrt(064)-rrt(065)+rrt(075)&
             +rrt(076)+rrt(095)+  2.d0 * rrt(096)+rrt(097)+rrt(111)+rrt(124)+rrt(125)+rrt(127)+rrt(129)+rrt(131)+rrt(132)-rrt(141)&
             +rrt(145)+rrt(146)+rrt(147)+rrt(148)+rrt(149)+rrt(150)+rrt(151)+rrt(152)+rrt(153)-rrt(159)-rrt(162)+rrt(174)&
             +  2.d0 * rrt(175)+rrt(176)-rrt(180)-rrt(181)+rrt(182)+rrt(187)-rrt(189)-rrt(190)+  2.d0 * rrt(191)+rrt(192)+rrt(195)&
             +rrt(196)+rrt(204)+rrt(209) 
  ydot(03) = +rrt(004)+rrt(005)+rrt(020)-rrt(024)-rrt(027)-rrt(028)-rrt(029)-rrt(030)-rrt(031)-rrt(032)-rrt(033)-rrt(034)-rrt(035)&
             -rrt(036)-rrt(037)-rrt(038)-rrt(039)+rrt(077)+rrt(078)-rrt(085)-rrt(086)-rrt(087)-rrt(088)+rrt(091)+rrt(105)+rrt(112)&
             +rrt(126)+rrt(127)+rrt(130)+rrt(132)-rrt(134)+rrt(135)+rrt(138)+rrt(139)-rrt(140)-rrt(142)-rrt(164)-rrt(168)+rrt(173)&
             +rrt(176)-rrt(177)+rrt(178)-rrt(179)+rrt(205)+rrt(208)+rrt(210) 
  ydot(04) = +rrt(009)-rrt(014)-rrt(015)-rrt(016)+rrt(145)+rrt(146)+rrt(147)+rrt(148)+rrt(149)+rrt(150)+rrt(151)+rrt(152) 
  ydot(05) = +rrt(010) 
  ydot(06) = +rrt(011) 
  ydot(07) = +rrt(027)+rrt(207)-rrt(208) 
  ydot(08) = +rrt(028)+rrt(206)-rrt(207) 
  ydot(09) = +rrt(029)-rrt(206) 
  ydot(10) = +rrt(041)+rrt(042)-rrt(145)-rrt(160)+rrt(203)-rrt(204) 
  ydot(11) = +rrt(043)-rrt(146)-rrt(161)+rrt(202)-rrt(203) 
  ydot(12) = +rrt(044)-rrt(147)+rrt(201)-rrt(202) 
  ydot(13) = +rrt(045)-rrt(148)+rrt(200)-rrt(201) 
  ydot(14) = +rrt(046)-rrt(149)+rrt(199)-rrt(200) 
  ydot(15) = +rrt(047)-rrt(150)+rrt(159)+rrt(198)-rrt(199) 
  ydot(16) = +rrt(048)-rrt(151)+rrt(160)+rrt(197)-rrt(198) 
  ydot(17) = +rrt(049)-rrt(152)+rrt(161)-rrt(197) 
  ydot(18) = +rrt(012) 
  ydot(19) = +rrt(013) 
  ydot(20) = +rrt(001) 
  ydot(21) = +rrt(030)+rrt(031)+rrt(032)+rrt(033)+rrt(034)+rrt(035)+rrt(036)+rrt(037)-rrt(205) 
  ydot(22) = +rrt(050)+rrt(051)+rrt(052)+rrt(067)+rrt(068)+rrt(069)+rrt(070)+rrt(114)-rrt(153)+rrt(156)+rrt(157)+rrt(158)+rrt(159)&
             +rrt(160)+rrt(161)+rrt(162)-rrt(186)+rrt(193)-rrt(195) 
  ydot(23) = +rrt(053)+rrt(054)+rrt(055)+rrt(071)+rrt(072)+rrt(073)+rrt(074)+rrt(113)+rrt(116)+rrt(154)-rrt(156)-rrt(157)-rrt(158)&
             -rrt(159)-rrt(160)-rrt(161)+rrt(162)-rrt(193)+rrt(194) 
  ydot(24) = +rrt(056)+rrt(057)+rrt(058)-rrt(154)-rrt(155)-rrt(196) 
  ydot(25) = +rrt(059)+rrt(060)+rrt(061)+rrt(155)-rrt(162)-rrt(194) 
  ydot(26) = +rrt(062)+rrt(064)+rrt(093)-rrt(163)-rrt(164)-rrt(165)+rrt(167)+rrt(169)-rrt(170) 
  ydot(27) = +rrt(065)+rrt(094)-rrt(166)-rrt(167)-rrt(168)-rrt(169)-rrt(171) 
  ydot(28) = +rrt(020)+rrt(023)+rrt(062)+rrt(064)+rrt(065)-rrt(066)-  2.d0 * rrt(067)-  2.d0 * rrt(068)-  2.d0 * rrt(069)&
             -  2.d0 * rrt(070)-  2.d0 * rrt(071)-  2.d0 * rrt(072)-  2.d0 * rrt(073)-  2.d0 * rrt(074)-  2.d0 * rrt(075)&
             -  2.d0 * rrt(076)-rrt(079)-rrt(080)-rrt(087)-rrt(088)+  2.d0 * rrt(092)+rrt(093)+rrt(094)+rrt(095)+rrt(098)+rrt(100)&
             +rrt(102)+rrt(108)+rrt(110)+rrt(113)+rrt(114)+rrt(115)+rrt(117)+rrt(119)-rrt(125)+rrt(126)+rrt(128)-rrt(131)-rrt(132)&
             +rrt(133)-rrt(140)+rrt(141)-rrt(144)+rrt(163)+rrt(166)+rrt(170)+rrt(171)+rrt(181)+rrt(183)+rrt(186)-rrt(187)-rrt(188)&
             -rrt(191)-rrt(209) 
  ydot(29) = +rrt(003)+rrt(005)+rrt(015)+  2.d0 * rrt(016)+rrt(018)+rrt(019)+rrt(022)+rrt(023)+rrt(024)+  2.d0 * rrt(038)&
             +  2.d0 * rrt(039)-rrt(040)-  2.d0 * rrt(077)-  2.d0 * rrt(078)-rrt(079)-rrt(080)-rrt(081)-rrt(082)-rrt(083)-rrt(084)&
             +  2.d0 * rrt(089)+  3.d0 * rrt(090)+rrt(091)+rrt(097)+rrt(099)+rrt(100)+rrt(101)+  2.d0 * rrt(102)+  2.d0 * rrt(103)&
             +rrt(104)+  2.d0 * rrt(106)+rrt(107)+rrt(109)+rrt(117)+rrt(118)+  2.d0 * rrt(119)+  2.d0 * rrt(120)+rrt(121)+rrt(122)&
             +  2.d0 * rrt(123)+rrt(124)+rrt(125)-rrt(126)+  2.d0 * rrt(129)-rrt(130)+  2.d0 * rrt(131)+rrt(134)-rrt(135)+rrt(137)&
             -rrt(139)+rrt(140)-rrt(141)+rrt(142)+rrt(153)+rrt(164)+rrt(168)+  3.d0 * rrt(172)+  2.d0 * rrt(173)+rrt(174)+rrt(175)&
             +rrt(177)+rrt(179)+rrt(180)-rrt(210) 
  ydot(30) = +rrt(007)+rrt(016)+rrt(019)-rrt(021)-rrt(022)-rrt(023)+rrt(079)+rrt(080)-rrt(081)-rrt(082)-rrt(085)-rrt(086)+rrt(101)&
             +rrt(103)+rrt(108)+rrt(118)+rrt(120)-rrt(125)-rrt(126)-  2.d0 * rrt(127)-  2.d0 * rrt(128)-  2.d0 * rrt(129)+rrt(130)&
             -rrt(133)+rrt(136)+rrt(138)+rrt(140)+rrt(141)-rrt(142)-rrt(143)+  2.d0 * rrt(144)+rrt(164)+rrt(165)+rrt(168)+rrt(184) 
  ydot(31) = +rrt(006)+rrt(008)+rrt(015)-rrt(017)-rrt(018)-rrt(019)-rrt(020)+rrt(081)+rrt(082)-rrt(083)-rrt(084)+rrt(087)+rrt(088)&
             +rrt(104)+rrt(105)+rrt(106)+rrt(121)+rrt(123)+rrt(128)-rrt(130)-rrt(131)-rrt(132)-rrt(133)-rrt(134)+rrt(135)&
             -  2.d0 * rrt(136)+rrt(137)+rrt(139)+rrt(142)+  2.d0 * rrt(143)-rrt(144)+rrt(153)+rrt(165)+rrt(185) 
  ydot(32) = +rrt(002)+rrt(003)+rrt(004)+rrt(005)+rrt(006)+rrt(007)-rrt(008)+rrt(014)+rrt(017)+rrt(018)+rrt(021)+rrt(022)-rrt(024)&
             +rrt(040)+rrt(063)+rrt(066)-rrt(089)-rrt(090)-rrt(091)-rrt(092)-rrt(093)-rrt(094)-rrt(095)-rrt(096)-rrt(097)-rrt(098)&
             -rrt(099)-rrt(100)-rrt(101)-rrt(102)-rrt(103)-rrt(104)-rrt(105)-rrt(106)-rrt(107)-rrt(108)-rrt(109)-rrt(110)-rrt(111)&
             -rrt(112)-rrt(113)-rrt(114)-rrt(115)-rrt(116)-rrt(117)-rrt(118)-rrt(119)-rrt(120)-rrt(121)-rrt(122)-rrt(123)-rrt(124) 
  ydot(33) = +rrt(008)+rrt(024)-rrt(172)-rrt(173)-rrt(174)-rrt(175)-rrt(176) 
  ydot(34) = +rrt(005)+rrt(022)+rrt(066)-rrt(098)-rrt(110)-rrt(115)-rrt(178)-rrt(189)+rrt(191) 
  ydot(35) = +rrt(063)-rrt(092)-rrt(093)-rrt(094)-rrt(111)-rrt(116)-rrt(174)-rrt(179)-rrt(186)+rrt(187)-rrt(188)-rrt(190)+rrt(192) 
  ydot(36) = -rrt(095)-rrt(113)-rrt(114)+rrt(186)-rrt(187)+rrt(188)+rrt(189) 
  ydot(37) = -rrt(096)-rrt(175)+rrt(190)-rrt(191)-rrt(192) 
  ydot(38) = +rrt(006)+rrt(040)-rrt(099)-rrt(109) 
  ydot(39) = +rrt(007)-rrt(089)-rrt(112)-rrt(172)-rrt(177)-rrt(180) 
  ydot(40) = -rrt(090)-rrt(091)-rrt(173)+rrt(177) 
  ydot(41) = +rrt(004)+rrt(018)+rrt(021)-rrt(100)-rrt(117)-rrt(181)-rrt(183) 
  ydot(42) = -rrt(097)-rrt(108)-rrt(124)-rrt(176)+rrt(178)+rrt(179)+rrt(180)+rrt(181)-rrt(182) 
  ydot(43) = +rrt(003)+rrt(017)-rrt(101)-rrt(102)-rrt(118)-rrt(119)-rrt(184) 
  ydot(44) = +rrt(002)+rrt(014)-rrt(103)-rrt(104)-rrt(120)-rrt(121)-rrt(185) 
  ydot(45) = -rrt(105)-rrt(106)-rrt(107)-rrt(122)-rrt(123)+rrt(182)+rrt(183)+rrt(184)+rrt(185) 
  ydot(46) = 0.0d0
  ydot(47) = 0.0d0
  ydot(48) = 0.0d0
  ydot(49) = -rrt(209) 
  ydot(50) = -rrt(210) 
  ydot(51) = +rrt(209)+rrt(210) 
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
  pd(18,01) = pd(18,01) + rrt(012) * density(32) 
  pd(18,32) = pd(18,32) + rrt(012) * density(01) 
  pd(01,01) = pd(01,01) - rrt(013) * density(32) 
  pd(01,32) = pd(01,32) - rrt(013) * density(01) 
  pd(19,01) = pd(19,01) + rrt(013) * density(32) 
  pd(19,32) = pd(19,32) + rrt(013) * density(01) 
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
  pd(07,03) = pd(07,03) + rrt(027) * density(32) 
  pd(07,32) = pd(07,32) + rrt(027) * density(03) 
  pd(03,03) = pd(03,03) - rrt(028) * density(32) 
  pd(03,32) = pd(03,32) - rrt(028) * density(03) 
  pd(08,03) = pd(08,03) + rrt(028) * density(32) 
  pd(08,32) = pd(08,32) + rrt(028) * density(03) 
  pd(03,03) = pd(03,03) - rrt(029) * density(32) 
  pd(03,32) = pd(03,32) - rrt(029) * density(03) 
  pd(09,03) = pd(09,03) + rrt(029) * density(32) 
  pd(09,32) = pd(09,32) + rrt(029) * density(03) 
  pd(03,03) = pd(03,03) - rrt(030) * density(32) 
  pd(03,32) = pd(03,32) - rrt(030) * density(03) 
  pd(21,03) = pd(21,03) + rrt(030) * density(32) 
  pd(21,32) = pd(21,32) + rrt(030) * density(03) 
  pd(03,03) = pd(03,03) - rrt(031) * density(32) 
  pd(03,32) = pd(03,32) - rrt(031) * density(03) 
  pd(21,03) = pd(21,03) + rrt(031) * density(32) 
  pd(21,32) = pd(21,32) + rrt(031) * density(03) 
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
  pd(29,03) = pd(29,03) + rrt(038) * density(32) * 2.0d0
  pd(29,32) = pd(29,32) + rrt(038) * density(03) * 2.0d0
  pd(03,03) = pd(03,03) - rrt(039) * density(32) 
  pd(03,32) = pd(03,32) - rrt(039) * density(03) 
  pd(29,03) = pd(29,03) + rrt(039) * density(32) * 2.0d0
  pd(29,32) = pd(29,32) + rrt(039) * density(03) * 2.0d0
  pd(29,29) = pd(29,29) - rrt(040) * density(32) 
  pd(29,32) = pd(29,32) - rrt(040) * density(29) 
  pd(32,29) = pd(32,29) + rrt(040) * density(32) 
  pd(32,32) = pd(32,32) + rrt(040) * density(29) 
  pd(38,29) = pd(38,29) + rrt(040) * density(32) 
  pd(38,32) = pd(38,32) + rrt(040) * density(29) 
  pd(02,02) = pd(02,02) - rrt(041) * density(32) 
  pd(02,32) = pd(02,32) - rrt(041) * density(02) 
  pd(10,02) = pd(10,02) + rrt(041) * density(32) 
  pd(10,32) = pd(10,32) + rrt(041) * density(02) 
  pd(02,02) = pd(02,02) - rrt(042) * density(32) 
  pd(02,32) = pd(02,32) - rrt(042) * density(02) 
  pd(10,02) = pd(10,02) + rrt(042) * density(32) 
  pd(10,32) = pd(10,32) + rrt(042) * density(02) 
  pd(02,02) = pd(02,02) - rrt(043) * density(32) 
  pd(02,32) = pd(02,32) - rrt(043) * density(02) 
  pd(11,02) = pd(11,02) + rrt(043) * density(32) 
  pd(11,32) = pd(11,32) + rrt(043) * density(02) 
  pd(02,02) = pd(02,02) - rrt(044) * density(32) 
  pd(02,32) = pd(02,32) - rrt(044) * density(02) 
  pd(12,02) = pd(12,02) + rrt(044) * density(32) 
  pd(12,32) = pd(12,32) + rrt(044) * density(02) 
  pd(02,02) = pd(02,02) - rrt(045) * density(32) 
  pd(02,32) = pd(02,32) - rrt(045) * density(02) 
  pd(13,02) = pd(13,02) + rrt(045) * density(32) 
  pd(13,32) = pd(13,32) + rrt(045) * density(02) 
  pd(02,02) = pd(02,02) - rrt(046) * density(32) 
  pd(02,32) = pd(02,32) - rrt(046) * density(02) 
  pd(14,02) = pd(14,02) + rrt(046) * density(32) 
  pd(14,32) = pd(14,32) + rrt(046) * density(02) 
  pd(02,02) = pd(02,02) - rrt(047) * density(32) 
  pd(02,32) = pd(02,32) - rrt(047) * density(02) 
  pd(15,02) = pd(15,02) + rrt(047) * density(32) 
  pd(15,32) = pd(15,32) + rrt(047) * density(02) 
  pd(02,02) = pd(02,02) - rrt(048) * density(32) 
  pd(02,32) = pd(02,32) - rrt(048) * density(02) 
  pd(16,02) = pd(16,02) + rrt(048) * density(32) 
  pd(16,32) = pd(16,32) + rrt(048) * density(02) 
  pd(02,02) = pd(02,02) - rrt(049) * density(32) 
  pd(02,32) = pd(02,32) - rrt(049) * density(02) 
  pd(17,02) = pd(17,02) + rrt(049) * density(32) 
  pd(17,32) = pd(17,32) + rrt(049) * density(02) 
  pd(02,02) = pd(02,02) - rrt(050) * density(32) 
  pd(02,32) = pd(02,32) - rrt(050) * density(02) 
  pd(22,02) = pd(22,02) + rrt(050) * density(32) 
  pd(22,32) = pd(22,32) + rrt(050) * density(02) 
  pd(02,02) = pd(02,02) - rrt(051) * density(32) 
  pd(02,32) = pd(02,32) - rrt(051) * density(02) 
  pd(22,02) = pd(22,02) + rrt(051) * density(32) 
  pd(22,32) = pd(22,32) + rrt(051) * density(02) 
  pd(02,02) = pd(02,02) - rrt(052) * density(32) 
  pd(02,32) = pd(02,32) - rrt(052) * density(02) 
  pd(22,02) = pd(22,02) + rrt(052) * density(32) 
  pd(22,32) = pd(22,32) + rrt(052) * density(02) 
  pd(02,02) = pd(02,02) - rrt(053) * density(32) 
  pd(02,32) = pd(02,32) - rrt(053) * density(02) 
  pd(23,02) = pd(23,02) + rrt(053) * density(32) 
  pd(23,32) = pd(23,32) + rrt(053) * density(02) 
  pd(02,02) = pd(02,02) - rrt(054) * density(32) 
  pd(02,32) = pd(02,32) - rrt(054) * density(02) 
  pd(23,02) = pd(23,02) + rrt(054) * density(32) 
  pd(23,32) = pd(23,32) + rrt(054) * density(02) 
  pd(02,02) = pd(02,02) - rrt(055) * density(32) 
  pd(02,32) = pd(02,32) - rrt(055) * density(02) 
  pd(23,02) = pd(23,02) + rrt(055) * density(32) 
  pd(23,32) = pd(23,32) + rrt(055) * density(02) 
  pd(02,02) = pd(02,02) - rrt(056) * density(32) 
  pd(02,32) = pd(02,32) - rrt(056) * density(02) 
  pd(24,02) = pd(24,02) + rrt(056) * density(32) 
  pd(24,32) = pd(24,32) + rrt(056) * density(02) 
  pd(02,02) = pd(02,02) - rrt(057) * density(32) 
  pd(02,32) = pd(02,32) - rrt(057) * density(02) 
  pd(24,02) = pd(24,02) + rrt(057) * density(32) 
  pd(24,32) = pd(24,32) + rrt(057) * density(02) 
  pd(02,02) = pd(02,02) - rrt(058) * density(32) 
  pd(02,32) = pd(02,32) - rrt(058) * density(02) 
  pd(24,02) = pd(24,02) + rrt(058) * density(32) 
  pd(24,32) = pd(24,32) + rrt(058) * density(02) 
  pd(02,02) = pd(02,02) - rrt(059) * density(32) 
  pd(02,32) = pd(02,32) - rrt(059) * density(02) 
  pd(25,02) = pd(25,02) + rrt(059) * density(32) 
  pd(25,32) = pd(25,32) + rrt(059) * density(02) 
  pd(02,02) = pd(02,02) - rrt(060) * density(32) 
  pd(02,32) = pd(02,32) - rrt(060) * density(02) 
  pd(25,02) = pd(25,02) + rrt(060) * density(32) 
  pd(25,32) = pd(25,32) + rrt(060) * density(02) 
  pd(02,02) = pd(02,02) - rrt(061) * density(32) 
  pd(02,32) = pd(02,32) - rrt(061) * density(02) 
  pd(25,02) = pd(25,02) + rrt(061) * density(32) 
  pd(25,32) = pd(25,32) + rrt(061) * density(02) 
  pd(02,02) = pd(02,02) - rrt(062) * density(32) 
  pd(02,32) = pd(02,32) - rrt(062) * density(02) 
  pd(26,02) = pd(26,02) + rrt(062) * density(32) 
  pd(26,32) = pd(26,32) + rrt(062) * density(02) 
  pd(28,02) = pd(28,02) + rrt(062) * density(32) 
  pd(28,32) = pd(28,32) + rrt(062) * density(02) 
  pd(02,02) = pd(02,02) - rrt(063) * density(32) 
  pd(02,32) = pd(02,32) - rrt(063) * density(02) 
  pd(32,02) = pd(32,02) + rrt(063) * density(32) 
  pd(32,32) = pd(32,32) + rrt(063) * density(02) 
  pd(35,02) = pd(35,02) + rrt(063) * density(32) 
  pd(35,32) = pd(35,32) + rrt(063) * density(02) 
  pd(02,02) = pd(02,02) - rrt(064) * density(32) 
  pd(02,32) = pd(02,32) - rrt(064) * density(02) 
  pd(26,02) = pd(26,02) + rrt(064) * density(32) 
  pd(26,32) = pd(26,32) + rrt(064) * density(02) 
  pd(28,02) = pd(28,02) + rrt(064) * density(32) 
  pd(28,32) = pd(28,32) + rrt(064) * density(02) 
  pd(02,02) = pd(02,02) - rrt(065) * density(32) 
  pd(02,32) = pd(02,32) - rrt(065) * density(02) 
  pd(27,02) = pd(27,02) + rrt(065) * density(32) 
  pd(27,32) = pd(27,32) + rrt(065) * density(02) 
  pd(28,02) = pd(28,02) + rrt(065) * density(32) 
  pd(28,32) = pd(28,32) + rrt(065) * density(02) 
  pd(28,28) = pd(28,28) - rrt(066) * density(32) 
  pd(28,32) = pd(28,32) - rrt(066) * density(28) 
  pd(32,28) = pd(32,28) + rrt(066) * density(32) 
  pd(32,32) = pd(32,32) + rrt(066) * density(28) 
  pd(34,28) = pd(34,28) + rrt(066) * density(32) 
  pd(34,32) = pd(34,32) + rrt(066) * density(28) 
  pd(22,02) = pd(22,02) + rrt(067) * density(28)**2 
  pd(22,28) = pd(22,28) + rrt(067) * density(02) * density(28) * 2.0d0
  pd(28,02) = pd(28,02) - rrt(067) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(067) * density(02) * density(28) * 4.0d0
  pd(22,03) = pd(22,03) + rrt(068) * density(28)**2 
  pd(22,28) = pd(22,28) + rrt(068) * density(03) * density(28) * 2.0d0
  pd(28,03) = pd(28,03) - rrt(068) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(068) * density(03) * density(28) * 4.0d0
  pd(22,28) = pd(22,28) + rrt(069) * density(28)**2 * 3.0d0
  pd(28,28) = pd(28,28) - rrt(069) * density(28)**2 * 6.0d0
  pd(22,28) = pd(22,28) + rrt(070) * density(28) * density(29) * 2.0d0
  pd(22,29) = pd(22,29) + rrt(070) * density(28)**2 
  pd(28,28) = pd(28,28) - rrt(070) * density(28) * density(29) * 4.0d0
  pd(28,29) = pd(28,29) - rrt(070) * density(28)**2 * 2.0d0
  pd(23,02) = pd(23,02) + rrt(071) * density(28)**2 
  pd(23,28) = pd(23,28) + rrt(071) * density(02) * density(28) * 2.0d0
  pd(28,02) = pd(28,02) - rrt(071) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(071) * density(02) * density(28) * 4.0d0
  pd(23,03) = pd(23,03) + rrt(072) * density(28)**2 
  pd(23,28) = pd(23,28) + rrt(072) * density(03) * density(28) * 2.0d0
  pd(28,03) = pd(28,03) - rrt(072) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(072) * density(03) * density(28) * 4.0d0
  pd(23,28) = pd(23,28) + rrt(073) * density(28)**2 * 3.0d0
  pd(28,28) = pd(28,28) - rrt(073) * density(28)**2 * 6.0d0
  pd(23,28) = pd(23,28) + rrt(074) * density(28) * density(29) * 2.0d0
  pd(23,29) = pd(23,29) + rrt(074) * density(28)**2 
  pd(28,28) = pd(28,28) - rrt(074) * density(28) * density(29) * 4.0d0
  pd(28,29) = pd(28,29) - rrt(074) * density(28)**2 * 2.0d0
  pd(02,02) = pd(02,02) + rrt(075) * density(28)**2 
  pd(02,28) = pd(02,28) + rrt(075) * density(02) * density(28) * 2.0d0
  pd(28,02) = pd(28,02) - rrt(075) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(075) * density(02) * density(28) * 4.0d0
  pd(02,03) = pd(02,03) + rrt(076) * density(28)**2 
  pd(02,28) = pd(02,28) + rrt(076) * density(03) * density(28) * 2.0d0
  pd(28,03) = pd(28,03) - rrt(076) * density(28)**2 * 2.0d0
  pd(28,28) = pd(28,28) - rrt(076) * density(03) * density(28) * 4.0d0
  pd(03,03) = pd(03,03) + rrt(077) * density(29)**2 
  pd(03,29) = pd(03,29) + rrt(077) * density(03) * density(29) * 2.0d0
  pd(29,03) = pd(29,03) - rrt(077) * density(29)**2 * 2.0d0
  pd(29,29) = pd(29,29) - rrt(077) * density(03) * density(29) * 4.0d0
  pd(03,02) = pd(03,02) + rrt(078) * density(29)**2 
  pd(03,29) = pd(03,29) + rrt(078) * density(02) * density(29) * 2.0d0
  pd(29,02) = pd(29,02) - rrt(078) * density(29)**2 * 2.0d0
  pd(29,29) = pd(29,29) - rrt(078) * density(02) * density(29) * 4.0d0
  pd(28,02) = pd(28,02) - rrt(079) * density(28) * density(29) 
  pd(28,28) = pd(28,28) - rrt(079) * density(02) * density(29) 
  pd(28,29) = pd(28,29) - rrt(079) * density(02) * density(28) 
  pd(29,02) = pd(29,02) - rrt(079) * density(28) * density(29) 
  pd(29,28) = pd(29,28) - rrt(079) * density(02) * density(29) 
  pd(29,29) = pd(29,29) - rrt(079) * density(02) * density(28) 
  pd(30,02) = pd(30,02) + rrt(079) * density(28) * density(29) 
  pd(30,28) = pd(30,28) + rrt(079) * density(02) * density(29) 
  pd(30,29) = pd(30,29) + rrt(079) * density(02) * density(28) 
  pd(28,03) = pd(28,03) - rrt(080) * density(28) * density(29) 
  pd(28,28) = pd(28,28) - rrt(080) * density(03) * density(29) 
  pd(28,29) = pd(28,29) - rrt(080) * density(03) * density(28) 
  pd(29,03) = pd(29,03) - rrt(080) * density(28) * density(29) 
  pd(29,28) = pd(29,28) - rrt(080) * density(03) * density(29) 
  pd(29,29) = pd(29,29) - rrt(080) * density(03) * density(28) 
  pd(30,03) = pd(30,03) + rrt(080) * density(28) * density(29) 
  pd(30,28) = pd(30,28) + rrt(080) * density(03) * density(29) 
  pd(30,29) = pd(30,29) + rrt(080) * density(03) * density(28) 
  pd(29,02) = pd(29,02) - rrt(081) * density(29) * density(30) 
  pd(29,29) = pd(29,29) - rrt(081) * density(02) * density(30) 
  pd(29,30) = pd(29,30) - rrt(081) * density(02) * density(29) 
  pd(30,02) = pd(30,02) - rrt(081) * density(29) * density(30) 
  pd(30,29) = pd(30,29) - rrt(081) * density(02) * density(30) 
  pd(30,30) = pd(30,30) - rrt(081) * density(02) * density(29) 
  pd(31,02) = pd(31,02) + rrt(081) * density(29) * density(30) 
  pd(31,29) = pd(31,29) + rrt(081) * density(02) * density(30) 
  pd(31,30) = pd(31,30) + rrt(081) * density(02) * density(29) 
  pd(29,03) = pd(29,03) - rrt(082) * density(29) * density(30) 
  pd(29,29) = pd(29,29) - rrt(082) * density(03) * density(30) 
  pd(29,30) = pd(29,30) - rrt(082) * density(03) * density(29) 
  pd(30,03) = pd(30,03) - rrt(082) * density(29) * density(30) 
  pd(30,29) = pd(30,29) - rrt(082) * density(03) * density(30) 
  pd(30,30) = pd(30,30) - rrt(082) * density(03) * density(29) 
  pd(31,03) = pd(31,03) + rrt(082) * density(29) * density(30) 
  pd(31,29) = pd(31,29) + rrt(082) * density(03) * density(30) 
  pd(31,30) = pd(31,30) + rrt(082) * density(03) * density(29) 
  pd(01,02) = pd(01,02) + rrt(083) * density(29) * density(31) 
  pd(01,29) = pd(01,29) + rrt(083) * density(02) * density(31) 
  pd(01,31) = pd(01,31) + rrt(083) * density(02) * density(29) 
  pd(29,02) = pd(29,02) - rrt(083) * density(29) * density(31) 
  pd(29,29) = pd(29,29) - rrt(083) * density(02) * density(31) 
  pd(29,31) = pd(29,31) - rrt(083) * density(02) * density(29) 
  pd(31,02) = pd(31,02) - rrt(083) * density(29) * density(31) 
  pd(31,29) = pd(31,29) - rrt(083) * density(02) * density(31) 
  pd(31,31) = pd(31,31) - rrt(083) * density(02) * density(29) 
  pd(01,03) = pd(01,03) + rrt(084) * density(29) * density(31) 
  pd(01,29) = pd(01,29) + rrt(084) * density(03) * density(31) 
  pd(01,31) = pd(01,31) + rrt(084) * density(03) * density(29) 
  pd(29,03) = pd(29,03) - rrt(084) * density(29) * density(31) 
  pd(29,29) = pd(29,29) - rrt(084) * density(03) * density(31) 
  pd(29,31) = pd(29,31) - rrt(084) * density(03) * density(29) 
  pd(31,03) = pd(31,03) - rrt(084) * density(29) * density(31) 
  pd(31,29) = pd(31,29) - rrt(084) * density(03) * density(31) 
  pd(31,31) = pd(31,31) - rrt(084) * density(03) * density(29) 
  pd(01,02) = pd(01,02) + rrt(085) * density(03) * density(30) 
  pd(01,03) = pd(01,03) + rrt(085) * density(02) * density(30) 
  pd(01,30) = pd(01,30) + rrt(085) * density(02) * density(03) 
  pd(03,02) = pd(03,02) - rrt(085) * density(03) * density(30) 
  pd(03,03) = pd(03,03) - rrt(085) * density(02) * density(30) 
  pd(03,30) = pd(03,30) - rrt(085) * density(02) * density(03) 
  pd(30,02) = pd(30,02) - rrt(085) * density(03) * density(30) 
  pd(30,03) = pd(30,03) - rrt(085) * density(02) * density(30) 
  pd(30,30) = pd(30,30) - rrt(085) * density(02) * density(03) 
  pd(01,03) = pd(01,03) + rrt(086) * density(03) * density(30) * 2.0d0
  pd(01,30) = pd(01,30) + rrt(086) * density(03)**2 
  pd(03,03) = pd(03,03) - rrt(086) * density(03) * density(30) * 2.0d0
  pd(03,30) = pd(03,30) - rrt(086) * density(03)**2 
  pd(30,03) = pd(30,03) - rrt(086) * density(03) * density(30) * 2.0d0
  pd(30,30) = pd(30,30) - rrt(086) * density(03)**2 
  pd(03,02) = pd(03,02) - rrt(087) * density(03) * density(28) 
  pd(03,03) = pd(03,03) - rrt(087) * density(02) * density(28) 
  pd(03,28) = pd(03,28) - rrt(087) * density(02) * density(03) 
  pd(28,02) = pd(28,02) - rrt(087) * density(03) * density(28) 
  pd(28,03) = pd(28,03) - rrt(087) * density(02) * density(28) 
  pd(28,28) = pd(28,28) - rrt(087) * density(02) * density(03) 
  pd(31,02) = pd(31,02) + rrt(087) * density(03) * density(28) 
  pd(31,03) = pd(31,03) + rrt(087) * density(02) * density(28) 
  pd(31,28) = pd(31,28) + rrt(087) * density(02) * density(03) 
  pd(03,03) = pd(03,03) - rrt(088) * density(03) * density(28) * 2.0d0
  pd(03,28) = pd(03,28) - rrt(088) * density(03)**2 
  pd(28,03) = pd(28,03) - rrt(088) * density(03) * density(28) * 2.0d0
  pd(28,28) = pd(28,28) - rrt(088) * density(03)**2 
  pd(31,03) = pd(31,03) + rrt(088) * density(03) * density(28) * 2.0d0
  pd(31,28) = pd(31,28) + rrt(088) * density(03)**2 
  pd(29,32) = pd(29,32) + rrt(089) * density(39) * 2.0d0
  pd(29,39) = pd(29,39) + rrt(089) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(089) * density(39) 
  pd(32,39) = pd(32,39) - rrt(089) * density(32) 
  pd(39,32) = pd(39,32) - rrt(089) * density(39) 
  pd(39,39) = pd(39,39) - rrt(089) * density(32) 
  pd(29,32) = pd(29,32) + rrt(090) * density(40) * 3.0d0
  pd(29,40) = pd(29,40) + rrt(090) * density(32) * 3.0d0
  pd(32,32) = pd(32,32) - rrt(090) * density(40) 
  pd(32,40) = pd(32,40) - rrt(090) * density(32) 
  pd(40,32) = pd(40,32) - rrt(090) * density(40) 
  pd(40,40) = pd(40,40) - rrt(090) * density(32) 
  pd(03,32) = pd(03,32) + rrt(091) * density(40) 
  pd(03,40) = pd(03,40) + rrt(091) * density(32) 
  pd(29,32) = pd(29,32) + rrt(091) * density(40) 
  pd(29,40) = pd(29,40) + rrt(091) * density(32) 
  pd(32,32) = pd(32,32) - rrt(091) * density(40) 
  pd(32,40) = pd(32,40) - rrt(091) * density(32) 
  pd(40,32) = pd(40,32) - rrt(091) * density(40) 
  pd(40,40) = pd(40,40) - rrt(091) * density(32) 
  pd(28,32) = pd(28,32) + rrt(092) * density(35) * 2.0d0
  pd(28,35) = pd(28,35) + rrt(092) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(092) * density(35) 
  pd(32,35) = pd(32,35) - rrt(092) * density(32) 
  pd(35,32) = pd(35,32) - rrt(092) * density(35) 
  pd(35,35) = pd(35,35) - rrt(092) * density(32) 
  pd(26,32) = pd(26,32) + rrt(093) * density(35) 
  pd(26,35) = pd(26,35) + rrt(093) * density(32) 
  pd(28,32) = pd(28,32) + rrt(093) * density(35) 
  pd(28,35) = pd(28,35) + rrt(093) * density(32) 
  pd(32,32) = pd(32,32) - rrt(093) * density(35) 
  pd(32,35) = pd(32,35) - rrt(093) * density(32) 
  pd(35,32) = pd(35,32) - rrt(093) * density(35) 
  pd(35,35) = pd(35,35) - rrt(093) * density(32) 
  pd(27,32) = pd(27,32) + rrt(094) * density(35) 
  pd(27,35) = pd(27,35) + rrt(094) * density(32) 
  pd(28,32) = pd(28,32) + rrt(094) * density(35) 
  pd(28,35) = pd(28,35) + rrt(094) * density(32) 
  pd(32,32) = pd(32,32) - rrt(094) * density(35) 
  pd(32,35) = pd(32,35) - rrt(094) * density(32) 
  pd(35,32) = pd(35,32) - rrt(094) * density(35) 
  pd(35,35) = pd(35,35) - rrt(094) * density(32) 
  pd(02,32) = pd(02,32) + rrt(095) * density(36) 
  pd(02,36) = pd(02,36) + rrt(095) * density(32) 
  pd(28,32) = pd(28,32) + rrt(095) * density(36) 
  pd(28,36) = pd(28,36) + rrt(095) * density(32) 
  pd(32,32) = pd(32,32) - rrt(095) * density(36) 
  pd(32,36) = pd(32,36) - rrt(095) * density(32) 
  pd(36,32) = pd(36,32) - rrt(095) * density(36) 
  pd(36,36) = pd(36,36) - rrt(095) * density(32) 
  pd(02,32) = pd(02,32) + rrt(096) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(096) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(096) * density(37) 
  pd(32,37) = pd(32,37) - rrt(096) * density(32) 
  pd(37,32) = pd(37,32) - rrt(096) * density(37) 
  pd(37,37) = pd(37,37) - rrt(096) * density(32) 
  pd(02,32) = pd(02,32) + rrt(097) * density(42) 
  pd(02,42) = pd(02,42) + rrt(097) * density(32) 
  pd(29,32) = pd(29,32) + rrt(097) * density(42) 
  pd(29,42) = pd(29,42) + rrt(097) * density(32) 
  pd(32,32) = pd(32,32) - rrt(097) * density(42) 
  pd(32,42) = pd(32,42) - rrt(097) * density(32) 
  pd(42,32) = pd(42,32) - rrt(097) * density(42) 
  pd(42,42) = pd(42,42) - rrt(097) * density(32) 
  pd(28,32) = pd(28,32) + rrt(098) * density(34) 
  pd(28,34) = pd(28,34) + rrt(098) * density(32) 
  pd(32,32) = pd(32,32) - rrt(098) * density(34) 
  pd(32,34) = pd(32,34) - rrt(098) * density(32) 
  pd(34,32) = pd(34,32) - rrt(098) * density(34) 
  pd(34,34) = pd(34,34) - rrt(098) * density(32) 
  pd(29,32) = pd(29,32) + rrt(099) * density(38) 
  pd(29,38) = pd(29,38) + rrt(099) * density(32) 
  pd(32,32) = pd(32,32) - rrt(099) * density(38) 
  pd(32,38) = pd(32,38) - rrt(099) * density(32) 
  pd(38,32) = pd(38,32) - rrt(099) * density(38) 
  pd(38,38) = pd(38,38) - rrt(099) * density(32) 
  pd(28,32) = pd(28,32) + rrt(100) * density(41) 
  pd(28,41) = pd(28,41) + rrt(100) * density(32) 
  pd(29,32) = pd(29,32) + rrt(100) * density(41) 
  pd(29,41) = pd(29,41) + rrt(100) * density(32) 
  pd(32,32) = pd(32,32) - rrt(100) * density(41) 
  pd(32,41) = pd(32,41) - rrt(100) * density(32) 
  pd(41,32) = pd(41,32) - rrt(100) * density(41) 
  pd(41,41) = pd(41,41) - rrt(100) * density(32) 
  pd(29,32) = pd(29,32) + rrt(101) * density(43) 
  pd(29,43) = pd(29,43) + rrt(101) * density(32) 
  pd(30,32) = pd(30,32) + rrt(101) * density(43) 
  pd(30,43) = pd(30,43) + rrt(101) * density(32) 
  pd(32,32) = pd(32,32) - rrt(101) * density(43) 
  pd(32,43) = pd(32,43) - rrt(101) * density(32) 
  pd(43,32) = pd(43,32) - rrt(101) * density(43) 
  pd(43,43) = pd(43,43) - rrt(101) * density(32) 
  pd(28,32) = pd(28,32) + rrt(102) * density(43) 
  pd(28,43) = pd(28,43) + rrt(102) * density(32) 
  pd(29,32) = pd(29,32) + rrt(102) * density(43) * 2.0d0
  pd(29,43) = pd(29,43) + rrt(102) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(102) * density(43) 
  pd(32,43) = pd(32,43) - rrt(102) * density(32) 
  pd(43,32) = pd(43,32) - rrt(102) * density(43) 
  pd(43,43) = pd(43,43) - rrt(102) * density(32) 
  pd(29,32) = pd(29,32) + rrt(103) * density(44) * 2.0d0
  pd(29,44) = pd(29,44) + rrt(103) * density(32) * 2.0d0
  pd(30,32) = pd(30,32) + rrt(103) * density(44) 
  pd(30,44) = pd(30,44) + rrt(103) * density(32) 
  pd(32,32) = pd(32,32) - rrt(103) * density(44) 
  pd(32,44) = pd(32,44) - rrt(103) * density(32) 
  pd(44,32) = pd(44,32) - rrt(103) * density(44) 
  pd(44,44) = pd(44,44) - rrt(103) * density(32) 
  pd(29,32) = pd(29,32) + rrt(104) * density(44) 
  pd(29,44) = pd(29,44) + rrt(104) * density(32) 
  pd(31,32) = pd(31,32) + rrt(104) * density(44) 
  pd(31,44) = pd(31,44) + rrt(104) * density(32) 
  pd(32,32) = pd(32,32) - rrt(104) * density(44) 
  pd(32,44) = pd(32,44) - rrt(104) * density(32) 
  pd(44,32) = pd(44,32) - rrt(104) * density(44) 
  pd(44,44) = pd(44,44) - rrt(104) * density(32) 
  pd(03,32) = pd(03,32) + rrt(105) * density(45) 
  pd(03,45) = pd(03,45) + rrt(105) * density(32) 
  pd(31,32) = pd(31,32) + rrt(105) * density(45) 
  pd(31,45) = pd(31,45) + rrt(105) * density(32) 
  pd(32,32) = pd(32,32) - rrt(105) * density(45) 
  pd(32,45) = pd(32,45) - rrt(105) * density(32) 
  pd(45,32) = pd(45,32) - rrt(105) * density(45) 
  pd(45,45) = pd(45,45) - rrt(105) * density(32) 
  pd(29,32) = pd(29,32) + rrt(106) * density(45) * 2.0d0
  pd(29,45) = pd(29,45) + rrt(106) * density(32) * 2.0d0
  pd(31,32) = pd(31,32) + rrt(106) * density(45) 
  pd(31,45) = pd(31,45) + rrt(106) * density(32) 
  pd(32,32) = pd(32,32) - rrt(106) * density(45) 
  pd(32,45) = pd(32,45) - rrt(106) * density(32) 
  pd(45,32) = pd(45,32) - rrt(106) * density(45) 
  pd(45,45) = pd(45,45) - rrt(106) * density(32) 
  pd(01,32) = pd(01,32) + rrt(107) * density(45) 
  pd(01,45) = pd(01,45) + rrt(107) * density(32) 
  pd(29,32) = pd(29,32) + rrt(107) * density(45) 
  pd(29,45) = pd(29,45) + rrt(107) * density(32) 
  pd(32,32) = pd(32,32) - rrt(107) * density(45) 
  pd(32,45) = pd(32,45) - rrt(107) * density(32) 
  pd(45,32) = pd(45,32) - rrt(107) * density(45) 
  pd(45,45) = pd(45,45) - rrt(107) * density(32) 
  pd(28,32) = pd(28,32) + rrt(108) * density(42) 
  pd(28,42) = pd(28,42) + rrt(108) * density(32) 
  pd(30,32) = pd(30,32) + rrt(108) * density(42) 
  pd(30,42) = pd(30,42) + rrt(108) * density(32) 
  pd(32,32) = pd(32,32) - rrt(108) * density(42) 
  pd(32,42) = pd(32,42) - rrt(108) * density(32) 
  pd(42,32) = pd(42,32) - rrt(108) * density(42) 
  pd(42,42) = pd(42,42) - rrt(108) * density(32) 
  pd(29,32) = pd(29,32) + rrt(109) * density(32) * density(38) * 2.0d0
  pd(29,38) = pd(29,38) + rrt(109) * density(32)**2 
  pd(32,32) = pd(32,32) - rrt(109) * density(32) * density(38) * 2.0d0
  pd(32,38) = pd(32,38) - rrt(109) * density(32)**2 
  pd(38,32) = pd(38,32) - rrt(109) * density(32) * density(38) * 2.0d0
  pd(38,38) = pd(38,38) - rrt(109) * density(32)**2 
  pd(28,32) = pd(28,32) + rrt(110) * density(32) * density(34) * 2.0d0
  pd(28,34) = pd(28,34) + rrt(110) * density(32)**2 
  pd(32,32) = pd(32,32) - rrt(110) * density(32) * density(34) * 2.0d0
  pd(32,34) = pd(32,34) - rrt(110) * density(32)**2 
  pd(34,32) = pd(34,32) - rrt(110) * density(32) * density(34) * 2.0d0
  pd(34,34) = pd(34,34) - rrt(110) * density(32)**2 
  pd(02,32) = pd(02,32) + rrt(111) * density(32) * density(35) * 2.0d0
  pd(02,35) = pd(02,35) + rrt(111) * density(32)**2 
  pd(32,32) = pd(32,32) - rrt(111) * density(32) * density(35) * 2.0d0
  pd(32,35) = pd(32,35) - rrt(111) * density(32)**2 
  pd(35,32) = pd(35,32) - rrt(111) * density(32) * density(35) * 2.0d0
  pd(35,35) = pd(35,35) - rrt(111) * density(32)**2 
  pd(03,32) = pd(03,32) + rrt(112) * density(32) * density(39) * 2.0d0
  pd(03,39) = pd(03,39) + rrt(112) * density(32)**2 
  pd(32,32) = pd(32,32) - rrt(112) * density(32) * density(39) * 2.0d0
  pd(32,39) = pd(32,39) - rrt(112) * density(32)**2 
  pd(39,32) = pd(39,32) - rrt(112) * density(32) * density(39) * 2.0d0
  pd(39,39) = pd(39,39) - rrt(112) * density(32)**2 
  pd(23,32) = pd(23,32) + rrt(113) * density(36) 
  pd(23,36) = pd(23,36) + rrt(113) * density(32) 
  pd(28,32) = pd(28,32) + rrt(113) * density(36) 
  pd(28,36) = pd(28,36) + rrt(113) * density(32) 
  pd(32,32) = pd(32,32) - rrt(113) * density(36) 
  pd(32,36) = pd(32,36) - rrt(113) * density(32) 
  pd(36,32) = pd(36,32) - rrt(113) * density(36) 
  pd(36,36) = pd(36,36) - rrt(113) * density(32) 
  pd(22,32) = pd(22,32) + rrt(114) * density(36) 
  pd(22,36) = pd(22,36) + rrt(114) * density(32) 
  pd(28,32) = pd(28,32) + rrt(114) * density(36) 
  pd(28,36) = pd(28,36) + rrt(114) * density(32) 
  pd(32,32) = pd(32,32) - rrt(114) * density(36) 
  pd(32,36) = pd(32,36) - rrt(114) * density(32) 
  pd(36,32) = pd(36,32) - rrt(114) * density(36) 
  pd(36,36) = pd(36,36) - rrt(114) * density(32) 
  pd(28,02) = pd(28,02) + rrt(115) * density(32) * density(34) 
  pd(28,32) = pd(28,32) + rrt(115) * density(02) * density(34) 
  pd(28,34) = pd(28,34) + rrt(115) * density(02) * density(32) 
  pd(32,02) = pd(32,02) - rrt(115) * density(32) * density(34) 
  pd(32,32) = pd(32,32) - rrt(115) * density(02) * density(34) 
  pd(32,34) = pd(32,34) - rrt(115) * density(02) * density(32) 
  pd(34,02) = pd(34,02) - rrt(115) * density(32) * density(34) 
  pd(34,32) = pd(34,32) - rrt(115) * density(02) * density(34) 
  pd(34,34) = pd(34,34) - rrt(115) * density(02) * density(32) 
  pd(23,02) = pd(23,02) + rrt(116) * density(32) * density(35) 
  pd(23,32) = pd(23,32) + rrt(116) * density(02) * density(35) 
  pd(23,35) = pd(23,35) + rrt(116) * density(02) * density(32) 
  pd(32,02) = pd(32,02) - rrt(116) * density(32) * density(35) 
  pd(32,32) = pd(32,32) - rrt(116) * density(02) * density(35) 
  pd(32,35) = pd(32,35) - rrt(116) * density(02) * density(32) 
  pd(35,02) = pd(35,02) - rrt(116) * density(32) * density(35) 
  pd(35,32) = pd(35,32) - rrt(116) * density(02) * density(35) 
  pd(35,35) = pd(35,35) - rrt(116) * density(02) * density(32) 
  pd(28,32) = pd(28,32) + rrt(117) * density(41) 
  pd(28,41) = pd(28,41) + rrt(117) * density(32) 
  pd(29,32) = pd(29,32) + rrt(117) * density(41) 
  pd(29,41) = pd(29,41) + rrt(117) * density(32) 
  pd(32,32) = pd(32,32) - rrt(117) * density(41) 
  pd(32,41) = pd(32,41) - rrt(117) * density(32) 
  pd(41,32) = pd(41,32) - rrt(117) * density(41) 
  pd(41,41) = pd(41,41) - rrt(117) * density(32) 
  pd(29,32) = pd(29,32) + rrt(118) * density(43) 
  pd(29,43) = pd(29,43) + rrt(118) * density(32) 
  pd(30,32) = pd(30,32) + rrt(118) * density(43) 
  pd(30,43) = pd(30,43) + rrt(118) * density(32) 
  pd(32,32) = pd(32,32) - rrt(118) * density(43) 
  pd(32,43) = pd(32,43) - rrt(118) * density(32) 
  pd(43,32) = pd(43,32) - rrt(118) * density(43) 
  pd(43,43) = pd(43,43) - rrt(118) * density(32) 
  pd(28,32) = pd(28,32) + rrt(119) * density(43) 
  pd(28,43) = pd(28,43) + rrt(119) * density(32) 
  pd(29,32) = pd(29,32) + rrt(119) * density(43) * 2.0d0
  pd(29,43) = pd(29,43) + rrt(119) * density(32) * 2.0d0
  pd(32,32) = pd(32,32) - rrt(119) * density(43) 
  pd(32,43) = pd(32,43) - rrt(119) * density(32) 
  pd(43,32) = pd(43,32) - rrt(119) * density(43) 
  pd(43,43) = pd(43,43) - rrt(119) * density(32) 
  pd(29,32) = pd(29,32) + rrt(120) * density(44) * 2.0d0
  pd(29,44) = pd(29,44) + rrt(120) * density(32) * 2.0d0
  pd(30,32) = pd(30,32) + rrt(120) * density(44) 
  pd(30,44) = pd(30,44) + rrt(120) * density(32) 
  pd(32,32) = pd(32,32) - rrt(120) * density(44) 
  pd(32,44) = pd(32,44) - rrt(120) * density(32) 
  pd(44,32) = pd(44,32) - rrt(120) * density(44) 
  pd(44,44) = pd(44,44) - rrt(120) * density(32) 
  pd(29,32) = pd(29,32) + rrt(121) * density(44) 
  pd(29,44) = pd(29,44) + rrt(121) * density(32) 
  pd(31,32) = pd(31,32) + rrt(121) * density(44) 
  pd(31,44) = pd(31,44) + rrt(121) * density(32) 
  pd(32,32) = pd(32,32) - rrt(121) * density(44) 
  pd(32,44) = pd(32,44) - rrt(121) * density(32) 
  pd(44,32) = pd(44,32) - rrt(121) * density(44) 
  pd(44,44) = pd(44,44) - rrt(121) * density(32) 
  pd(01,32) = pd(01,32) + rrt(122) * density(45) 
  pd(01,45) = pd(01,45) + rrt(122) * density(32) 
  pd(29,32) = pd(29,32) + rrt(122) * density(45) 
  pd(29,45) = pd(29,45) + rrt(122) * density(32) 
  pd(32,32) = pd(32,32) - rrt(122) * density(45) 
  pd(32,45) = pd(32,45) - rrt(122) * density(32) 
  pd(45,32) = pd(45,32) - rrt(122) * density(45) 
  pd(45,45) = pd(45,45) - rrt(122) * density(32) 
  pd(29,32) = pd(29,32) + rrt(123) * density(45) * 2.0d0
  pd(29,45) = pd(29,45) + rrt(123) * density(32) * 2.0d0
  pd(31,32) = pd(31,32) + rrt(123) * density(45) 
  pd(31,45) = pd(31,45) + rrt(123) * density(32) 
  pd(32,32) = pd(32,32) - rrt(123) * density(45) 
  pd(32,45) = pd(32,45) - rrt(123) * density(32) 
  pd(45,32) = pd(45,32) - rrt(123) * density(45) 
  pd(45,45) = pd(45,45) - rrt(123) * density(32) 
  pd(02,32) = pd(02,32) + rrt(124) * density(42) 
  pd(02,42) = pd(02,42) + rrt(124) * density(32) 
  pd(29,32) = pd(29,32) + rrt(124) * density(42) 
  pd(29,42) = pd(29,42) + rrt(124) * density(32) 
  pd(32,32) = pd(32,32) - rrt(124) * density(42) 
  pd(32,42) = pd(32,42) - rrt(124) * density(32) 
  pd(42,32) = pd(42,32) - rrt(124) * density(42) 
  pd(42,42) = pd(42,42) - rrt(124) * density(32) 
  pd(02,28) = pd(02,28) + rrt(125) * density(30) 
  pd(02,30) = pd(02,30) + rrt(125) * density(28) 
  pd(28,28) = pd(28,28) - rrt(125) * density(30) 
  pd(28,30) = pd(28,30) - rrt(125) * density(28) 
  pd(29,28) = pd(29,28) + rrt(125) * density(30) 
  pd(29,30) = pd(29,30) + rrt(125) * density(28) 
  pd(30,28) = pd(30,28) - rrt(125) * density(30) 
  pd(30,30) = pd(30,30) - rrt(125) * density(28) 
  pd(03,29) = pd(03,29) + rrt(126) * density(30) 
  pd(03,30) = pd(03,30) + rrt(126) * density(29) 
  pd(28,29) = pd(28,29) + rrt(126) * density(30) 
  pd(28,30) = pd(28,30) + rrt(126) * density(29) 
  pd(29,29) = pd(29,29) - rrt(126) * density(30) 
  pd(29,30) = pd(29,30) - rrt(126) * density(29) 
  pd(30,29) = pd(30,29) - rrt(126) * density(30) 
  pd(30,30) = pd(30,30) - rrt(126) * density(29) 
  pd(02,30) = pd(02,30) + rrt(127) * density(30) * 2.0d0
  pd(03,30) = pd(03,30) + rrt(127) * density(30) * 2.0d0
  pd(30,30) = pd(30,30) - rrt(127) * density(30) * 4.0d0
  pd(28,30) = pd(28,30) + rrt(128) * density(30) * 2.0d0
  pd(30,30) = pd(30,30) - rrt(128) * density(30) * 4.0d0
  pd(31,30) = pd(31,30) + rrt(128) * density(30) * 2.0d0
  pd(02,30) = pd(02,30) + rrt(129) * density(30) * 2.0d0
  pd(29,30) = pd(29,30) + rrt(129) * density(30) * 4.0d0
  pd(30,30) = pd(30,30) - rrt(129) * density(30) * 4.0d0
  pd(03,29) = pd(03,29) + rrt(130) * density(31) 
  pd(03,31) = pd(03,31) + rrt(130) * density(29) 
  pd(29,29) = pd(29,29) - rrt(130) * density(31) 
  pd(29,31) = pd(29,31) - rrt(130) * density(29) 
  pd(30,29) = pd(30,29) + rrt(130) * density(31) 
  pd(30,31) = pd(30,31) + rrt(130) * density(29) 
  pd(31,29) = pd(31,29) - rrt(130) * density(31) 
  pd(31,31) = pd(31,31) - rrt(130) * density(29) 
  pd(02,28) = pd(02,28) + rrt(131) * density(31) 
  pd(02,31) = pd(02,31) + rrt(131) * density(28) 
  pd(28,28) = pd(28,28) - rrt(131) * density(31) 
  pd(28,31) = pd(28,31) - rrt(131) * density(28) 
  pd(29,28) = pd(29,28) + rrt(131) * density(31) * 2.0d0
  pd(29,31) = pd(29,31) + rrt(131) * density(28) * 2.0d0
  pd(31,28) = pd(31,28) - rrt(131) * density(31) 
  pd(31,31) = pd(31,31) - rrt(131) * density(28) 
  pd(02,28) = pd(02,28) + rrt(132) * density(31) 
  pd(02,31) = pd(02,31) + rrt(132) * density(28) 
  pd(03,28) = pd(03,28) + rrt(132) * density(31) 
  pd(03,31) = pd(03,31) + rrt(132) * density(28) 
  pd(28,28) = pd(28,28) - rrt(132) * density(31) 
  pd(28,31) = pd(28,31) - rrt(132) * density(28) 
  pd(31,28) = pd(31,28) - rrt(132) * density(31) 
  pd(31,31) = pd(31,31) - rrt(132) * density(28) 
  pd(01,30) = pd(01,30) + rrt(133) * density(31) 
  pd(01,31) = pd(01,31) + rrt(133) * density(30) 
  pd(28,30) = pd(28,30) + rrt(133) * density(31) 
  pd(28,31) = pd(28,31) + rrt(133) * density(30) 
  pd(30,30) = pd(30,30) - rrt(133) * density(31) 
  pd(30,31) = pd(30,31) - rrt(133) * density(30) 
  pd(31,30) = pd(31,30) - rrt(133) * density(31) 
  pd(31,31) = pd(31,31) - rrt(133) * density(30) 
  pd(01,03) = pd(01,03) + rrt(134) * density(31) 
  pd(01,31) = pd(01,31) + rrt(134) * density(03) 
  pd(03,03) = pd(03,03) - rrt(134) * density(31) 
  pd(03,31) = pd(03,31) - rrt(134) * density(03) 
  pd(29,03) = pd(29,03) + rrt(134) * density(31) 
  pd(29,31) = pd(29,31) + rrt(134) * density(03) 
  pd(31,03) = pd(31,03) - rrt(134) * density(31) 
  pd(31,31) = pd(31,31) - rrt(134) * density(03) 
  pd(01,01) = pd(01,01) - rrt(135) * density(29) 
  pd(01,29) = pd(01,29) - rrt(135) * density(01) 
  pd(03,01) = pd(03,01) + rrt(135) * density(29) 
  pd(03,29) = pd(03,29) + rrt(135) * density(01) 
  pd(29,01) = pd(29,01) - rrt(135) * density(29) 
  pd(29,29) = pd(29,29) - rrt(135) * density(01) 
  pd(31,01) = pd(31,01) + rrt(135) * density(29) 
  pd(31,29) = pd(31,29) + rrt(135) * density(01) 
  pd(01,31) = pd(01,31) + rrt(136) * density(31) * 2.0d0
  pd(30,31) = pd(30,31) + rrt(136) * density(31) * 2.0d0
  pd(31,31) = pd(31,31) - rrt(136) * density(31) * 4.0d0
  pd(01,01) = pd(01,01) - rrt(137) 
  pd(29,01) = pd(29,01) + rrt(137) 
  pd(31,01) = pd(31,01) + rrt(137) 
  pd(01,01) = pd(01,01) - rrt(138) 
  pd(03,01) = pd(03,01) + rrt(138) 
  pd(30,01) = pd(30,01) + rrt(138) 
  pd(01,01) = pd(01,01) - rrt(139) * density(29) 
  pd(01,29) = pd(01,29) - rrt(139) * density(01) 
  pd(03,01) = pd(03,01) + rrt(139) * density(29) 
  pd(03,29) = pd(03,29) + rrt(139) * density(01) 
  pd(29,01) = pd(29,01) - rrt(139) * density(29) 
  pd(29,29) = pd(29,29) - rrt(139) * density(01) 
  pd(31,01) = pd(31,01) + rrt(139) * density(29) 
  pd(31,29) = pd(31,29) + rrt(139) * density(01) 
  pd(03,03) = pd(03,03) - rrt(140) * density(28) 
  pd(03,28) = pd(03,28) - rrt(140) * density(03) 
  pd(28,03) = pd(28,03) - rrt(140) * density(28) 
  pd(28,28) = pd(28,28) - rrt(140) * density(03) 
  pd(29,03) = pd(29,03) + rrt(140) * density(28) 
  pd(29,28) = pd(29,28) + rrt(140) * density(03) 
  pd(30,03) = pd(30,03) + rrt(140) * density(28) 
  pd(30,28) = pd(30,28) + rrt(140) * density(03) 
  pd(02,02) = pd(02,02) - rrt(141) * density(29) 
  pd(02,29) = pd(02,29) - rrt(141) * density(02) 
  pd(28,02) = pd(28,02) + rrt(141) * density(29) 
  pd(28,29) = pd(28,29) + rrt(141) * density(02) 
  pd(29,02) = pd(29,02) - rrt(141) * density(29) 
  pd(29,29) = pd(29,29) - rrt(141) * density(02) 
  pd(30,02) = pd(30,02) + rrt(141) * density(29) 
  pd(30,29) = pd(30,29) + rrt(141) * density(02) 
  pd(03,03) = pd(03,03) - rrt(142) * density(30) 
  pd(03,30) = pd(03,30) - rrt(142) * density(03) 
  pd(29,03) = pd(29,03) + rrt(142) * density(30) 
  pd(29,30) = pd(29,30) + rrt(142) * density(03) 
  pd(30,03) = pd(30,03) - rrt(142) * density(30) 
  pd(30,30) = pd(30,30) - rrt(142) * density(03) 
  pd(31,03) = pd(31,03) + rrt(142) * density(30) 
  pd(31,30) = pd(31,30) + rrt(142) * density(03) 
  pd(01,01) = pd(01,01) - rrt(143) * density(30) 
  pd(01,30) = pd(01,30) - rrt(143) * density(01) 
  pd(30,01) = pd(30,01) - rrt(143) * density(30) 
  pd(30,30) = pd(30,30) - rrt(143) * density(01) 
  pd(31,01) = pd(31,01) + rrt(143) * density(30) * 2.0d0
  pd(31,30) = pd(31,30) + rrt(143) * density(01) * 2.0d0
  pd(28,28) = pd(28,28) - rrt(144) * density(31) 
  pd(28,31) = pd(28,31) - rrt(144) * density(28) 
  pd(30,28) = pd(30,28) + rrt(144) * density(31) * 2.0d0
  pd(30,31) = pd(30,31) + rrt(144) * density(28) * 2.0d0
  pd(31,28) = pd(31,28) - rrt(144) * density(31) 
  pd(31,31) = pd(31,31) - rrt(144) * density(28) 
  pd(01,01) = pd(01,01) - rrt(145) * density(10) 
  pd(01,10) = pd(01,10) - rrt(145) * density(01) 
  pd(02,01) = pd(02,01) + rrt(145) * density(10) 
  pd(02,10) = pd(02,10) + rrt(145) * density(01) 
  pd(04,01) = pd(04,01) + rrt(145) * density(10) 
  pd(04,10) = pd(04,10) + rrt(145) * density(01) 
  pd(10,01) = pd(10,01) - rrt(145) * density(10) 
  pd(10,10) = pd(10,10) - rrt(145) * density(01) 
  pd(01,01) = pd(01,01) - rrt(146) * density(11) 
  pd(01,11) = pd(01,11) - rrt(146) * density(01) 
  pd(02,01) = pd(02,01) + rrt(146) * density(11) 
  pd(02,11) = pd(02,11) + rrt(146) * density(01) 
  pd(04,01) = pd(04,01) + rrt(146) * density(11) 
  pd(04,11) = pd(04,11) + rrt(146) * density(01) 
  pd(11,01) = pd(11,01) - rrt(146) * density(11) 
  pd(11,11) = pd(11,11) - rrt(146) * density(01) 
  pd(01,01) = pd(01,01) - rrt(147) * density(12) 
  pd(01,12) = pd(01,12) - rrt(147) * density(01) 
  pd(02,01) = pd(02,01) + rrt(147) * density(12) 
  pd(02,12) = pd(02,12) + rrt(147) * density(01) 
  pd(04,01) = pd(04,01) + rrt(147) * density(12) 
  pd(04,12) = pd(04,12) + rrt(147) * density(01) 
  pd(12,01) = pd(12,01) - rrt(147) * density(12) 
  pd(12,12) = pd(12,12) - rrt(147) * density(01) 
  pd(01,01) = pd(01,01) - rrt(148) * density(13) 
  pd(01,13) = pd(01,13) - rrt(148) * density(01) 
  pd(02,01) = pd(02,01) + rrt(148) * density(13) 
  pd(02,13) = pd(02,13) + rrt(148) * density(01) 
  pd(04,01) = pd(04,01) + rrt(148) * density(13) 
  pd(04,13) = pd(04,13) + rrt(148) * density(01) 
  pd(13,01) = pd(13,01) - rrt(148) * density(13) 
  pd(13,13) = pd(13,13) - rrt(148) * density(01) 
  pd(01,01) = pd(01,01) - rrt(149) * density(14) 
  pd(01,14) = pd(01,14) - rrt(149) * density(01) 
  pd(02,01) = pd(02,01) + rrt(149) * density(14) 
  pd(02,14) = pd(02,14) + rrt(149) * density(01) 
  pd(04,01) = pd(04,01) + rrt(149) * density(14) 
  pd(04,14) = pd(04,14) + rrt(149) * density(01) 
  pd(14,01) = pd(14,01) - rrt(149) * density(14) 
  pd(14,14) = pd(14,14) - rrt(149) * density(01) 
  pd(01,01) = pd(01,01) - rrt(150) * density(15) 
  pd(01,15) = pd(01,15) - rrt(150) * density(01) 
  pd(02,01) = pd(02,01) + rrt(150) * density(15) 
  pd(02,15) = pd(02,15) + rrt(150) * density(01) 
  pd(04,01) = pd(04,01) + rrt(150) * density(15) 
  pd(04,15) = pd(04,15) + rrt(150) * density(01) 
  pd(15,01) = pd(15,01) - rrt(150) * density(15) 
  pd(15,15) = pd(15,15) - rrt(150) * density(01) 
  pd(01,01) = pd(01,01) - rrt(151) * density(16) 
  pd(01,16) = pd(01,16) - rrt(151) * density(01) 
  pd(02,01) = pd(02,01) + rrt(151) * density(16) 
  pd(02,16) = pd(02,16) + rrt(151) * density(01) 
  pd(04,01) = pd(04,01) + rrt(151) * density(16) 
  pd(04,16) = pd(04,16) + rrt(151) * density(01) 
  pd(16,01) = pd(16,01) - rrt(151) * density(16) 
  pd(16,16) = pd(16,16) - rrt(151) * density(01) 
  pd(01,01) = pd(01,01) - rrt(152) * density(17) 
  pd(01,17) = pd(01,17) - rrt(152) * density(01) 
  pd(02,01) = pd(02,01) + rrt(152) * density(17) 
  pd(02,17) = pd(02,17) + rrt(152) * density(01) 
  pd(04,01) = pd(04,01) + rrt(152) * density(17) 
  pd(04,17) = pd(04,17) + rrt(152) * density(01) 
  pd(17,01) = pd(17,01) - rrt(152) * density(17) 
  pd(17,17) = pd(17,17) - rrt(152) * density(01) 
  pd(01,01) = pd(01,01) - rrt(153) * density(22) 
  pd(01,22) = pd(01,22) - rrt(153) * density(01) 
  pd(02,01) = pd(02,01) + rrt(153) * density(22) 
  pd(02,22) = pd(02,22) + rrt(153) * density(01) 
  pd(22,01) = pd(22,01) - rrt(153) * density(22) 
  pd(22,22) = pd(22,22) - rrt(153) * density(01) 
  pd(29,01) = pd(29,01) + rrt(153) * density(22) 
  pd(29,22) = pd(29,22) + rrt(153) * density(01) 
  pd(31,01) = pd(31,01) + rrt(153) * density(22) 
  pd(31,22) = pd(31,22) + rrt(153) * density(01) 
  pd(23,02) = pd(23,02) + rrt(154) * density(24) 
  pd(23,24) = pd(23,24) + rrt(154) * density(02) 
  pd(24,02) = pd(24,02) - rrt(154) * density(24) 
  pd(24,24) = pd(24,24) - rrt(154) * density(02) 
  pd(24,02) = pd(24,02) - rrt(155) * density(24) 
  pd(24,24) = pd(24,24) - rrt(155) * density(02) 
  pd(25,02) = pd(25,02) + rrt(155) * density(24) 
  pd(25,24) = pd(25,24) + rrt(155) * density(02) 
  pd(22,03) = pd(22,03) + rrt(156) * density(23) 
  pd(22,23) = pd(22,23) + rrt(156) * density(03) 
  pd(23,03) = pd(23,03) - rrt(156) * density(23) 
  pd(23,23) = pd(23,23) - rrt(156) * density(03) 
  pd(22,02) = pd(22,02) + rrt(157) * density(23) 
  pd(22,23) = pd(22,23) + rrt(157) * density(02) 
  pd(23,02) = pd(23,02) - rrt(157) * density(23) 
  pd(23,23) = pd(23,23) - rrt(157) * density(02) 
  pd(22,23) = pd(22,23) + rrt(158) * density(28) 
  pd(22,28) = pd(22,28) + rrt(158) * density(23) 
  pd(23,23) = pd(23,23) - rrt(158) * density(28) 
  pd(23,28) = pd(23,28) - rrt(158) * density(23) 
  pd(02,02) = pd(02,02) - rrt(159) * density(23) 
  pd(02,23) = pd(02,23) - rrt(159) * density(02) 
  pd(15,02) = pd(15,02) + rrt(159) * density(23) 
  pd(15,23) = pd(15,23) + rrt(159) * density(02) 
  pd(22,02) = pd(22,02) + rrt(159) * density(23) 
  pd(22,23) = pd(22,23) + rrt(159) * density(02) 
  pd(23,02) = pd(23,02) - rrt(159) * density(23) 
  pd(23,23) = pd(23,23) - rrt(159) * density(02) 
  pd(10,10) = pd(10,10) - rrt(160) * density(23) 
  pd(10,23) = pd(10,23) - rrt(160) * density(10) 
  pd(16,10) = pd(16,10) + rrt(160) * density(23) 
  pd(16,23) = pd(16,23) + rrt(160) * density(10) 
  pd(22,10) = pd(22,10) + rrt(160) * density(23) 
  pd(22,23) = pd(22,23) + rrt(160) * density(10) 
  pd(23,10) = pd(23,10) - rrt(160) * density(23) 
  pd(23,23) = pd(23,23) - rrt(160) * density(10) 
  pd(11,11) = pd(11,11) - rrt(161) * density(23) 
  pd(11,23) = pd(11,23) - rrt(161) * density(11) 
  pd(17,11) = pd(17,11) + rrt(161) * density(23) 
  pd(17,23) = pd(17,23) + rrt(161) * density(11) 
  pd(22,11) = pd(22,11) + rrt(161) * density(23) 
  pd(22,23) = pd(22,23) + rrt(161) * density(11) 
  pd(23,11) = pd(23,11) - rrt(161) * density(23) 
  pd(23,23) = pd(23,23) - rrt(161) * density(11) 
  pd(02,02) = pd(02,02) - rrt(162) * density(25) 
  pd(02,25) = pd(02,25) - rrt(162) * density(02) 
  pd(22,02) = pd(22,02) + rrt(162) * density(25) 
  pd(22,25) = pd(22,25) + rrt(162) * density(02) 
  pd(23,02) = pd(23,02) + rrt(162) * density(25) 
  pd(23,25) = pd(23,25) + rrt(162) * density(02) 
  pd(25,02) = pd(25,02) - rrt(162) * density(25) 
  pd(25,25) = pd(25,25) - rrt(162) * density(02) 
  pd(26,02) = pd(26,02) - rrt(163) * density(26) 
  pd(26,26) = pd(26,26) - rrt(163) * density(02) 
  pd(28,02) = pd(28,02) + rrt(163) * density(26) 
  pd(28,26) = pd(28,26) + rrt(163) * density(02) 
  pd(03,03) = pd(03,03) - rrt(164) * density(26) 
  pd(03,26) = pd(03,26) - rrt(164) * density(03) 
  pd(26,03) = pd(26,03) - rrt(164) * density(26) 
  pd(26,26) = pd(26,26) - rrt(164) * density(03) 
  pd(29,03) = pd(29,03) + rrt(164) * density(26) 
  pd(29,26) = pd(29,26) + rrt(164) * density(03) 
  pd(30,03) = pd(30,03) + rrt(164) * density(26) 
  pd(30,26) = pd(30,26) + rrt(164) * density(03) 
  pd(01,01) = pd(01,01) - rrt(165) * density(26) 
  pd(01,26) = pd(01,26) - rrt(165) * density(01) 
  pd(26,01) = pd(26,01) - rrt(165) * density(26) 
  pd(26,26) = pd(26,26) - rrt(165) * density(01) 
  pd(30,01) = pd(30,01) + rrt(165) * density(26) 
  pd(30,26) = pd(30,26) + rrt(165) * density(01) 
  pd(31,01) = pd(31,01) + rrt(165) * density(26) 
  pd(31,26) = pd(31,26) + rrt(165) * density(01) 
  pd(27,02) = pd(27,02) - rrt(166) * density(27) 
  pd(27,27) = pd(27,27) - rrt(166) * density(02) 
  pd(28,02) = pd(28,02) + rrt(166) * density(27) 
  pd(28,27) = pd(28,27) + rrt(166) * density(02) 
  pd(26,27) = pd(26,27) + rrt(167) * density(28) 
  pd(26,28) = pd(26,28) + rrt(167) * density(27) 
  pd(27,27) = pd(27,27) - rrt(167) * density(28) 
  pd(27,28) = pd(27,28) - rrt(167) * density(27) 
  pd(03,03) = pd(03,03) - rrt(168) * density(27) 
  pd(03,27) = pd(03,27) - rrt(168) * density(03) 
  pd(27,03) = pd(27,03) - rrt(168) * density(27) 
  pd(27,27) = pd(27,27) - rrt(168) * density(03) 
  pd(29,03) = pd(29,03) + rrt(168) * density(27) 
  pd(29,27) = pd(29,27) + rrt(168) * density(03) 
  pd(30,03) = pd(30,03) + rrt(168) * density(27) 
  pd(30,27) = pd(30,27) + rrt(168) * density(03) 
  pd(26,27) = pd(26,27) + rrt(169) 
  pd(27,27) = pd(27,27) - rrt(169) 
  pd(26,26) = pd(26,26) - rrt(170) 
  pd(28,26) = pd(28,26) + rrt(170) 
  pd(27,27) = pd(27,27) - rrt(171) 
  pd(28,27) = pd(28,27) + rrt(171) 
  pd(29,33) = pd(29,33) + rrt(172) * density(39) * 3.0d0
  pd(29,39) = pd(29,39) + rrt(172) * density(33) * 3.0d0
  pd(33,33) = pd(33,33) - rrt(172) * density(39) 
  pd(33,39) = pd(33,39) - rrt(172) * density(33) 
  pd(39,33) = pd(39,33) - rrt(172) * density(39) 
  pd(39,39) = pd(39,39) - rrt(172) * density(33) 
  pd(03,33) = pd(03,33) + rrt(173) * density(40) 
  pd(03,40) = pd(03,40) + rrt(173) * density(33) 
  pd(29,33) = pd(29,33) + rrt(173) * density(40) * 2.0d0
  pd(29,40) = pd(29,40) + rrt(173) * density(33) * 2.0d0
  pd(33,33) = pd(33,33) - rrt(173) * density(40) 
  pd(33,40) = pd(33,40) - rrt(173) * density(33) 
  pd(40,33) = pd(40,33) - rrt(173) * density(40) 
  pd(40,40) = pd(40,40) - rrt(173) * density(33) 
  pd(02,33) = pd(02,33) + rrt(174) * density(35) 
  pd(02,35) = pd(02,35) + rrt(174) * density(33) 
  pd(29,33) = pd(29,33) + rrt(174) * density(35) 
  pd(29,35) = pd(29,35) + rrt(174) * density(33) 
  pd(33,33) = pd(33,33) - rrt(174) * density(35) 
  pd(33,35) = pd(33,35) - rrt(174) * density(33) 
  pd(35,33) = pd(35,33) - rrt(174) * density(35) 
  pd(35,35) = pd(35,35) - rrt(174) * density(33) 
  pd(02,33) = pd(02,33) + rrt(175) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(175) * density(33) * 2.0d0
  pd(29,33) = pd(29,33) + rrt(175) * density(37) 
  pd(29,37) = pd(29,37) + rrt(175) * density(33) 
  pd(33,33) = pd(33,33) - rrt(175) * density(37) 
  pd(33,37) = pd(33,37) - rrt(175) * density(33) 
  pd(37,33) = pd(37,33) - rrt(175) * density(37) 
  pd(37,37) = pd(37,37) - rrt(175) * density(33) 
  pd(02,33) = pd(02,33) + rrt(176) * density(42) 
  pd(02,42) = pd(02,42) + rrt(176) * density(33) 
  pd(03,33) = pd(03,33) + rrt(176) * density(42) 
  pd(03,42) = pd(03,42) + rrt(176) * density(33) 
  pd(33,33) = pd(33,33) - rrt(176) * density(42) 
  pd(33,42) = pd(33,42) - rrt(176) * density(33) 
  pd(42,33) = pd(42,33) - rrt(176) * density(42) 
  pd(42,42) = pd(42,42) - rrt(176) * density(33) 
  pd(03,03) = pd(03,03) - rrt(177) * density(39) 
  pd(03,39) = pd(03,39) - rrt(177) * density(03) 
  pd(29,03) = pd(29,03) + rrt(177) * density(39) 
  pd(29,39) = pd(29,39) + rrt(177) * density(03) 
  pd(39,03) = pd(39,03) - rrt(177) * density(39) 
  pd(39,39) = pd(39,39) - rrt(177) * density(03) 
  pd(40,03) = pd(40,03) + rrt(177) * density(39) 
  pd(40,39) = pd(40,39) + rrt(177) * density(03) 
  pd(01,01) = pd(01,01) - rrt(178) * density(34) 
  pd(01,34) = pd(01,34) - rrt(178) * density(01) 
  pd(03,01) = pd(03,01) + rrt(178) * density(34) 
  pd(03,34) = pd(03,34) + rrt(178) * density(01) 
  pd(34,01) = pd(34,01) - rrt(178) * density(34) 
  pd(34,34) = pd(34,34) - rrt(178) * density(01) 
  pd(42,01) = pd(42,01) + rrt(178) * density(34) 
  pd(42,34) = pd(42,34) + rrt(178) * density(01) 
  pd(03,03) = pd(03,03) - rrt(179) * density(35) 
  pd(03,35) = pd(03,35) - rrt(179) * density(03) 
  pd(29,03) = pd(29,03) + rrt(179) * density(35) 
  pd(29,35) = pd(29,35) + rrt(179) * density(03) 
  pd(35,03) = pd(35,03) - rrt(179) * density(35) 
  pd(35,35) = pd(35,35) - rrt(179) * density(03) 
  pd(42,03) = pd(42,03) + rrt(179) * density(35) 
  pd(42,35) = pd(42,35) + rrt(179) * density(03) 
  pd(02,02) = pd(02,02) - rrt(180) * density(39) 
  pd(02,39) = pd(02,39) - rrt(180) * density(02) 
  pd(29,02) = pd(29,02) + rrt(180) * density(39) 
  pd(29,39) = pd(29,39) + rrt(180) * density(02) 
  pd(39,02) = pd(39,02) - rrt(180) * density(39) 
  pd(39,39) = pd(39,39) - rrt(180) * density(02) 
  pd(42,02) = pd(42,02) + rrt(180) * density(39) 
  pd(42,39) = pd(42,39) + rrt(180) * density(02) 
  pd(02,02) = pd(02,02) - rrt(181) * density(41) 
  pd(02,41) = pd(02,41) - rrt(181) * density(02) 
  pd(28,02) = pd(28,02) + rrt(181) * density(41) 
  pd(28,41) = pd(28,41) + rrt(181) * density(02) 
  pd(41,02) = pd(41,02) - rrt(181) * density(41) 
  pd(41,41) = pd(41,41) - rrt(181) * density(02) 
  pd(42,02) = pd(42,02) + rrt(181) * density(41) 
  pd(42,41) = pd(42,41) + rrt(181) * density(02) 
  pd(01,01) = pd(01,01) - rrt(182) * density(42) 
  pd(01,42) = pd(01,42) - rrt(182) * density(01) 
  pd(02,01) = pd(02,01) + rrt(182) * density(42) 
  pd(02,42) = pd(02,42) + rrt(182) * density(01) 
  pd(42,01) = pd(42,01) - rrt(182) * density(42) 
  pd(42,42) = pd(42,42) - rrt(182) * density(01) 
  pd(45,01) = pd(45,01) + rrt(182) * density(42) 
  pd(45,42) = pd(45,42) + rrt(182) * density(01) 
  pd(01,01) = pd(01,01) - rrt(183) * density(41) 
  pd(01,41) = pd(01,41) - rrt(183) * density(01) 
  pd(28,01) = pd(28,01) + rrt(183) * density(41) 
  pd(28,41) = pd(28,41) + rrt(183) * density(01) 
  pd(41,01) = pd(41,01) - rrt(183) * density(41) 
  pd(41,41) = pd(41,41) - rrt(183) * density(01) 
  pd(45,01) = pd(45,01) + rrt(183) * density(41) 
  pd(45,41) = pd(45,41) + rrt(183) * density(01) 
  pd(01,01) = pd(01,01) - rrt(184) * density(43) 
  pd(01,43) = pd(01,43) - rrt(184) * density(01) 
  pd(30,01) = pd(30,01) + rrt(184) * density(43) 
  pd(30,43) = pd(30,43) + rrt(184) * density(01) 
  pd(43,01) = pd(43,01) - rrt(184) * density(43) 
  pd(43,43) = pd(43,43) - rrt(184) * density(01) 
  pd(45,01) = pd(45,01) + rrt(184) * density(43) 
  pd(45,43) = pd(45,43) + rrt(184) * density(01) 
  pd(01,01) = pd(01,01) - rrt(185) * density(44) 
  pd(01,44) = pd(01,44) - rrt(185) * density(01) 
  pd(31,01) = pd(31,01) + rrt(185) * density(44) 
  pd(31,44) = pd(31,44) + rrt(185) * density(01) 
  pd(44,01) = pd(44,01) - rrt(185) * density(44) 
  pd(44,44) = pd(44,44) - rrt(185) * density(01) 
  pd(45,01) = pd(45,01) + rrt(185) * density(44) 
  pd(45,44) = pd(45,44) + rrt(185) * density(01) 
  pd(22,22) = pd(22,22) - rrt(186) * density(35) 
  pd(22,35) = pd(22,35) - rrt(186) * density(22) 
  pd(28,22) = pd(28,22) + rrt(186) * density(35) 
  pd(28,35) = pd(28,35) + rrt(186) * density(22) 
  pd(35,22) = pd(35,22) - rrt(186) * density(35) 
  pd(35,35) = pd(35,35) - rrt(186) * density(22) 
  pd(36,22) = pd(36,22) + rrt(186) * density(35) 
  pd(36,35) = pd(36,35) + rrt(186) * density(22) 
  pd(02,28) = pd(02,28) + rrt(187) * density(36) 
  pd(02,36) = pd(02,36) + rrt(187) * density(28) 
  pd(28,28) = pd(28,28) - rrt(187) * density(36) 
  pd(28,36) = pd(28,36) - rrt(187) * density(28) 
  pd(35,28) = pd(35,28) + rrt(187) * density(36) 
  pd(35,36) = pd(35,36) + rrt(187) * density(28) 
  pd(36,28) = pd(36,28) - rrt(187) * density(36) 
  pd(36,36) = pd(36,36) - rrt(187) * density(28) 
  pd(28,02) = pd(28,02) - rrt(188) * density(28) * density(35) 
  pd(28,28) = pd(28,28) - rrt(188) * density(02) * density(35) 
  pd(28,35) = pd(28,35) - rrt(188) * density(02) * density(28) 
  pd(35,02) = pd(35,02) - rrt(188) * density(28) * density(35) 
  pd(35,28) = pd(35,28) - rrt(188) * density(02) * density(35) 
  pd(35,35) = pd(35,35) - rrt(188) * density(02) * density(28) 
  pd(36,02) = pd(36,02) + rrt(188) * density(28) * density(35) 
  pd(36,28) = pd(36,28) + rrt(188) * density(02) * density(35) 
  pd(36,35) = pd(36,35) + rrt(188) * density(02) * density(28) 
  pd(02,02) = pd(02,02) - rrt(189) * density(02) * density(34) * 2.0d0
  pd(02,34) = pd(02,34) - rrt(189) * density(02)**2 
  pd(34,02) = pd(34,02) - rrt(189) * density(02) * density(34) * 2.0d0
  pd(34,34) = pd(34,34) - rrt(189) * density(02)**2 
  pd(36,02) = pd(36,02) + rrt(189) * density(02) * density(34) * 2.0d0
  pd(36,34) = pd(36,34) + rrt(189) * density(02)**2 
  pd(02,02) = pd(02,02) - rrt(190) * density(02) * density(35) * 2.0d0
  pd(02,35) = pd(02,35) - rrt(190) * density(02)**2 
  pd(35,02) = pd(35,02) - rrt(190) * density(02) * density(35) * 2.0d0
  pd(35,35) = pd(35,35) - rrt(190) * density(02)**2 
  pd(37,02) = pd(37,02) + rrt(190) * density(02) * density(35) * 2.0d0
  pd(37,35) = pd(37,35) + rrt(190) * density(02)**2 
  pd(02,28) = pd(02,28) + rrt(191) * density(37) * 2.0d0
  pd(02,37) = pd(02,37) + rrt(191) * density(28) * 2.0d0
  pd(28,28) = pd(28,28) - rrt(191) * density(37) 
  pd(28,37) = pd(28,37) - rrt(191) * density(28) 
  pd(34,28) = pd(34,28) + rrt(191) * density(37) 
  pd(34,37) = pd(34,37) + rrt(191) * density(28) 
  pd(37,28) = pd(37,28) - rrt(191) * density(37) 
  pd(37,37) = pd(37,37) - rrt(191) * density(28) 
  pd(02,02) = pd(02,02) + rrt(192) * density(37) 
  pd(02,37) = pd(02,37) + rrt(192) * density(02) 
  pd(35,02) = pd(35,02) + rrt(192) * density(37) 
  pd(35,37) = pd(35,37) + rrt(192) * density(02) 
  pd(37,02) = pd(37,02) - rrt(192) * density(37) 
  pd(37,37) = pd(37,37) - rrt(192) * density(02) 
  pd(22,23) = pd(22,23) + rrt(193) 
  pd(23,23) = pd(23,23) - rrt(193) 
  pd(23,25) = pd(23,25) + rrt(194) 
  pd(25,25) = pd(25,25) - rrt(194) 
  pd(02,22) = pd(02,22) + rrt(195) 
  pd(22,22) = pd(22,22) - rrt(195) 
  pd(02,24) = pd(02,24) + rrt(196) 
  pd(24,24) = pd(24,24) - rrt(196) 
  pd(16,17) = pd(16,17) + rrt(197) 
  pd(17,17) = pd(17,17) - rrt(197) 
  pd(15,16) = pd(15,16) + rrt(198) 
  pd(16,16) = pd(16,16) - rrt(198) 
  pd(14,15) = pd(14,15) + rrt(199) 
  pd(15,15) = pd(15,15) - rrt(199) 
  pd(13,14) = pd(13,14) + rrt(200) 
  pd(14,14) = pd(14,14) - rrt(200) 
  pd(12,13) = pd(12,13) + rrt(201) 
  pd(13,13) = pd(13,13) - rrt(201) 
  pd(11,12) = pd(11,12) + rrt(202) 
  pd(12,12) = pd(12,12) - rrt(202) 
  pd(10,11) = pd(10,11) + rrt(203) 
  pd(11,11) = pd(11,11) - rrt(203) 
  pd(02,10) = pd(02,10) + rrt(204) 
  pd(10,10) = pd(10,10) - rrt(204) 
  pd(03,21) = pd(03,21) + rrt(205) 
  pd(21,21) = pd(21,21) - rrt(205) 
  pd(08,09) = pd(08,09) + rrt(206) 
  pd(09,09) = pd(09,09) - rrt(206) 
  pd(07,08) = pd(07,08) + rrt(207) 
  pd(08,08) = pd(08,08) - rrt(207) 
  pd(03,07) = pd(03,07) + rrt(208) 
  pd(07,07) = pd(07,07) - rrt(208) 
  pd(02,28) = pd(02,28) + rrt(209) * density(49) 
  pd(02,49) = pd(02,49) + rrt(209) * density(28) 
  pd(28,28) = pd(28,28) - rrt(209) * density(49) 
  pd(28,49) = pd(28,49) - rrt(209) * density(28) 
  pd(49,28) = pd(49,28) - rrt(209) * density(49) 
  pd(49,49) = pd(49,49) - rrt(209) * density(28) 
  pd(51,28) = pd(51,28) + rrt(209) * density(49) 
  pd(51,49) = pd(51,49) + rrt(209) * density(28) 
  pd(03,29) = pd(03,29) + rrt(210) * density(50) 
  pd(03,50) = pd(03,50) + rrt(210) * density(29) 
  pd(29,29) = pd(29,29) - rrt(210) * density(50) 
  pd(29,50) = pd(29,50) - rrt(210) * density(29) 
  pd(50,29) = pd(50,29) - rrt(210) * density(50) 
  pd(50,50) = pd(50,50) - rrt(210) * density(29) 
  pd(51,29) = pd(51,29) + rrt(210) * density(50) 
  pd(51,50) = pd(51,50) + rrt(210) * density(29) 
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
  double precision :: Te
  double precision :: ANY_NEUTRAL
  call ZDPlasKin_bolsig_rates()
  Tgas = ZDPlasKin_cfg(1)
  Te  = ZDPlasKin_cfg(4)
  call ZDPlasKin_get_density_total(ALL_NEUTRAL=ANY_NEUTRAL)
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
  rrt(067) = 1.70D-33*1.0D0
  rrt(068) = rrt(67)
  rrt(069) = 1.00D-32*1.0D0
  rrt(070) = rrt(69)
  rrt(071) = 2.40D-33*1.0D0
  rrt(072) = rrt(71)
  rrt(073) = 1.40D-32*1.0D0
  rrt(074) = rrt(73)
  rrt(075) = 8.30D-34*EXP(500.0D0/TGAS)*1.0D0
  rrt(076) = rrt(75)
  rrt(077) = 8.80D-33*(300.0D0/TGAS)**0.60
  rrt(078) = 8.30D-33*(300.0D0/TGAS)
  rrt(079) = 1.00D-33*1.0D0
  rrt(080) = rrt(79)
  rrt(081) = rrt(69)
  rrt(082) = rrt(69)
  rrt(083) = 5.50D-30*1.0D0
  rrt(084) = rrt(83)
  rrt(085) = 2.50D-35*(TGAS/300.0D0)*EXP(1700.0D0/TGAS)*1.0D0
  rrt(086) = rrt(85)
  rrt(087) = 2.60D-37*1.0D0
  rrt(088) = rrt(87)
  rrt(089) = 3.00D-08*(300.0D0/TE)**0.50
  rrt(090) = 1.10D-07*(300.0D0/TE)**0.97
  rrt(091) = 4.50D-08*(300.0D0/TE)**0.97
  rrt(092) = 9.00D-08*(300.0D0/TE)**0.39
  rrt(093) = 8.10D-08*(300.0D0/TE)**0.39
  rrt(094) = 9.00D-09*(300.0D0/TE)**0.39
  rrt(095) = 2.00D-07*(300.0D0/TE)**0.50
  rrt(096) = 2.30D-06*(300.0D0/TE)**0.53
  rrt(097) = 7.10D-07*(300.0D0/TE)**0.72
  rrt(098) = 3.50D-12*(300.0D0/TE)**0.53*EXP(3.2D0/TE)
  rrt(099) = 3.50D-12*(300.0D0/TE)**0.75
  rrt(100) = 4.30D-08*(300.0D0/TE)**0.50
  rrt(101) = 9.21D-08*(300.0D0/TE)**0.79*EXP(-17.1D0/TE)
  rrt(102) = 1.78D-07*(300.0D0/TE)**0.80*EXP(-17.1D0/TE)
  rrt(103) = 1.55D-07*(300.0D0/TE)**0.50
  rrt(104) = rrt(103)
  rrt(105) = 4.72D-08*(300.0D0/TE)**0.60
  rrt(106) = 3.77D-08*(300.0D0/TE)**0.60
  rrt(107) = 8.49D-07*(300.0D0/TE)**0.60
  rrt(108) = 1.92D-08*(300.0D0/TE)**0.84
  rrt(109) = 1.29D-19*(300.0D0/TE)**4.50
  rrt(110) = 1.61D-19*(300.0D0/TE)**4.50
  rrt(111) = 2.08D-19*(300.0D0/TE)**4.50
  rrt(112) = 1.99D-19*(300.0D0/TE)**4.50
  rrt(113) = 4.30D-07*(300.0D0/TE)**0.50
  rrt(114) = rrt(113)
  rrt(115) = 9.35D-21*(300.0D0/TE)**2.50
  rrt(116) = rrt(115)
  rrt(117) = 4.30D-8*(0.026/TE)**0.5
  rrt(118) = 1.02D-7*(0.026/TE)**0.5
  rrt(119) = 1.98D-7*(0.026/TE)**0.5
  rrt(120) = 1.55D-7*(0.026/TE)**0.5
  rrt(121) = rrt(120)
  rrt(122) = 8.01D-7*(0.026/TE)**0.605
  rrt(123) = 1.23D-7*(0.026/TE)**0.605
  rrt(124) = 7.1D-7*(0.026/TE)**0.72
  rrt(125) = 5D-11
  rrt(126) = 5.4D-11*EXP(-165/TGAS)
  rrt(127) = 5D-14*(TGAS/300)
  rrt(128) = 1.7D-12*(TGAS/300)**1.5
  rrt(129) = 8.5D-11
  rrt(130) = 6.6D-11*EXP(-1840/TGAS)
  rrt(131) = 1.2D-10
  rrt(132) = 1.2D-10
  rrt(133) = 1.66D-12
  rrt(134) = 5.4D-11*EXP(-6492/TGAS)
  rrt(135) = 8.4D-14*(TGAS/300)**4.1*EXP(-4760/TGAS)
  rrt(136) = 5.07D-15*(298.0D0/TGAS)**3.53*EXP(-278.0D0/TGAS)
  rrt(137) = 4.17D-8*EXP(-47149.0D0/TGAS)*ANY_NEUTRAL
  rrt(138) = 1.05D-9*EXP(-47029.0D0/TGAS)*ANY_NEUTRAL
  rrt(139) = 8.40D-14*(TGAS/300)**4.1*EXP(-4760/TGAS)
  rrt(140) = 3.90D-10*EXP(-15775.0D0/TGAS)
  rrt(141) = 5.27D-10*(298/TGAS)**0.5*EXP(-74453.0D0/TGAS)
  rrt(142) = 3.50D-11*EXP(-7758.0D0/TGAS)
  rrt(143) = 2.33D-14*(298.0D0/TGAS)**3.41*EXP(-7350.0D0/TGAS)
  rrt(144) = 2.99D-13*EXP(-7600.0D0/TGAS)*2
  rrt(145) = 8.6D-11
  rrt(146) = 1.5D-10
  rrt(147) = 1.2D-10
  rrt(148) = 1.6D-10
  rrt(149) = 1.5D-10
  rrt(150) = 2.3D-10
  rrt(151) = 4.5D-11
  rrt(152) = 1.1D-10
  rrt(153) = 8.50D-11
  rrt(154) = 1.90D-13
  rrt(155) = 1.00D-11*EXP(-30500.0D0/TGAS)
  rrt(156) = 2.50D-11
  rrt(157) = 3.00D-11
  rrt(158) = 1.00D-10
  rrt(159) = 3.00D-11
  rrt(160) = 3.00D-11
  rrt(161) = 3.00D-11
  rrt(162) = 4.60D-10*EXP(-28900.0D0/TGAS)
  rrt(163) = 2.30D-14*EXP(-510/TGAS)
  rrt(164) = 2.30D-12
  rrt(165) = 1.10D-10
  rrt(166) = 2.00D-18
  rrt(167) = 1.80D-12
  rrt(168) = 2.50D-14
  rrt(169) = 1.58D-01
  rrt(170) = 2.04D-05
  rrt(171) = 9.00D-02
  rrt(172) = 2.00D-7*(300.0D0/TGAS)
  rrt(173) = rrt(172)
  rrt(174) = rrt(172)
  rrt(175) = rrt(172)
  rrt(176) = rrt(172)
  rrt(177) = 2.00D-9
  rrt(178) = 2.12D-10
  rrt(179) = 2.00D-9
  rrt(180) = 2.00D-9
  rrt(181) = 6.5D-10
  rrt(182) = 2.30D-9
  rrt(183) = 6.00D-10
  rrt(184) = 1.15D-9
  rrt(185) = 2.10D-9
  rrt(186) = 3.00D-10
  rrt(187) = 6.60D-11
  rrt(188) = 9.00D-30*EXP(400.0D0/TGAS)
  rrt(189) = 1.70D-29*(300.0D0/TGAS)**2.1
  rrt(190) = 5.20D-29*(300.0D0/TGAS)**2.2
  rrt(191) = 1.00D-11
  rrt(192) = 2.10D-16*EXP(TGAS/121.0D0)
  rrt(193) = 1.34D5
  rrt(194) = 2.45D7
  rrt(195) = 74.1
  rrt(196) = 74.1
  rrt(197) = 33.4
  rrt(198) = 33.4
  rrt(199) = 33.4
  rrt(200) = 33.4
  rrt(201) = 33.4
  rrt(202) = 33.4
  rrt(203) = 33.4
  rrt(204) = 33.4
  rrt(205) = 27.8
  rrt(206) = 27.8
  rrt(207) = 27.8
  rrt(208) = 27.8
  rrt(209) = 2.74E-15
  rrt(210) = 2.56E-15
  where( lreaction_block(:) ) rrt(:) = 0.0d0
  return
end subroutine ZDPlasKin_reac_rates
!-----------------------------------------------------------------------------------------------------------------------------------
!
! END OF FILE
!
!-----------------------------------------------------------------------------------------------------------------------------------

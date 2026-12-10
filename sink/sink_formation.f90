module sink_formation_module
#if NDIM==3 && defined(HYDRO) && defined(GRAV) && !defined(_CUDA)
  use amr_parameters, only: virial_oct_cells=>twotondim
  use hydro_parameters, only: virial_nener=>nener
  private :: virial_oct_cells, virial_nener
#endif
#ifdef _CUDA
  use clump_device, only: gpu_sink_formation, gpu_sink_clump
#endif

  type :: out_sink_formation_t
     real(kind=8)::mass
  end type out_sink_formation_t

#if NDIM==3 && defined(HYDRO) && defined(GRAV) && !defined(_CUDA)
  private :: apply_sink_clump_checks
  type, private :: sink_virial_peak
     real(kind=8) :: peak_position(3)=0d0, centre(3)=0d0
     real(kind=8) :: balance=0d0
     logical :: candidate=.false.
  end type sink_virial_peak

  type, private :: sink_virial_grid
     integer :: patch(virial_oct_cells)
     logical :: refined(virial_oct_cells)
     real(kind=8) :: hydro(virial_oct_cells,5+virial_nener)
#ifdef MHD
     real(kind=8) :: field(virial_oct_cells,6)
#endif
  end type sink_virial_grid
  ! Cache records carry the gas centre and accumulate only the surface contribution.
  type(sink_virial_peak), allocatable, private :: virial_peaks(:)
  private :: apply_sink_virial_faces, accumulate_virial_faces, read_virial_gas
  private :: pack_virial_peak, unpack_virial_reference, init_virial_peak, combine_virial_peak
  private :: pack_virial_grid, unpack_virial_grid
#endif

contains
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine m_sink_formation(pst)
  use mdl_module
  use ramses_commons, only: pst_t
  use clump_merger_module, only: r_deallocate_clump
  use mdl_parameters
  implicit none
  type(pst_t)::pst

  type(out_sink_formation_t)::output_sink
  double precision::ttend, ttstart

  ! The first force solve follows sink formation in the coarse step.
  if(pst%s%r%sink_virial_check.and.pst%s%g%nstep_coarse==0)return

  write(*,*)'Entering sink formation'
  ttstart = mdl_wtime(pst%s%mdl)

  !----------------------------
  ! Find sink formation sites
  !----------------------------
  call m_sink_formation_site(pst)

  !----------------------------
  ! Create sink particles
  !----------------------------
  if(pst%s%c%npeak_tot>0)then
     call r_sink_formation(pst,pst%s%r%levelmin,1,output_sink,2)
     if(output_sink%mass>0)then
        pst%s%g%mass_sink_tot=pst%s%g%mass_sink_tot+output_sink%mass
     endif
  endif

  !----------------------------
  ! Output sink properties
  !----------------------------
!  if(pst%s%r%sink_dump)call dump_sink_particles(pst)

  !----------------------------
  ! Deallocate all peak arrays
  !----------------------------
  call r_deallocate_clump(pst)

  ttend = mdl_wtime(pst%s%mdl)
  print '(A,F0.7)',' Time elapsed in creating sinks: ',ttend-ttstart

end subroutine m_sink_formation
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine dump_sink_particles(pst)
    use amr_parameters, only: ndim,flen
    use ramses_commons, only: pst_t
    use output_part_module, only: r_output_part
    use output_clump_module, only: r_output_clump
    use mdl_module, only: mdl_mkdir
    use output_amr_module, only: r_output_amr,output_info
    use output_poisson_module, only: r_output_poisson,in_output_poisson_t
    implicit none
    type(pst_t)::pst
    ! Local variables
    integer::dummy(1)
    character(LEN=flen)::filename,filedir
    integer,dimension(1:flen/4)::input_array
    character(len=20) :: str

    filedir='dump/'
    call mdl_mkdir(pst%s%mdl,filedir)
    write(str,'(I0)') pst%s%g%nstep_coarse
    filedir='dump/'//TRIM(str)//'_'

    filename=TRIM(filedir) ! Note that suffix will be added later
    input_array=transfer(filename,input_array)
    !in_output_poisson%filename=TRIM(filedir)//'grav.'
    if(pst%s%r%verbose)write(*,*)'Writing particle files'
    if(pst%s%c%npeak_tot>0)then
       call r_output_clump(pst,input_array,flen/4,dummy,0)
    endif

    !call r_output_poisson(pst,in_output_poisson,storage_size(in_output_poisson)/32)
    !call r_output_part(pst,input_array,flen/4,dummy,0)
    !filename=TRIM(filedir)//'amr.'
    !input_array=transfer(filename,input_array)
    !call r_output_amr(pst,input_array,flen/4,dummy,0)
    !filename=TRIM(filedir)//'info.txt'
    !call output_info(pst%s%r,pst%s%g,filename)

end subroutine dump_sink_particles
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_sink_formation(pst,ilevel,input_size,output,output_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  type(out_sink_formation_t)::output,next_output

  integer::ilevel
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_SINK_FORMATION,pst%iUpper+1,input_size,output_size,ilevel)
     call r_sink_formation(pst%pLower,ilevel,input_size,output,output_size)
     call mdl_get_reply(pst%s%mdl,rID,output_size,next_output)
     output%mass=output%mass+next_output%mass
  else
#ifdef _CUDA
     call gpu_sink_formation(pst%s,output%mass)
#else
     call sink_formation(pst%s,output%mass)
#endif
  endif

end subroutine r_sink_formation
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine sink_formation(s,msink_loc)
  use rng
  use constants
  use hydro_parameters, only: nvar
#if NFLUID>0
  use hydro_parameters, only: nfluid, irhomf
#endif
  use amr_parameters, only: ndim, twotondim
  use ramses_commons, only: ramses_t
#ifndef WITHOUTMPI
  use mpi
#endif
  implicit none
  type(ramses_t)::s
  real(kind=8)::msink_loc
  !-------------------------------------------------------------------
  ! Spawn sink particles from clumps using various formation criteria.
  ! We use the RAMSES clump finder PHEW for the clumps detection.
  !-------------------------------------------------------------------
#if NDIM>2
#ifndef WITHOUTMPI
  integer::info
  integer,dimension(1:s%g%ncpu)::nsink_cpu_tot
#endif
  real(kind=8)::dx,vol,scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
  integer(kind=8),dimension(0:s%g%ncpu)::nsink_cum
  integer,dimension(1:s%g%ncpu)::nsink_cpu
  integer::i,j,icpu,ilevel,nsink_loc,igrid,ind,idim
  real(kind=8)::purity,mseed
#if NFLUID>0
  integer::ifluid
  real(kind=8)::mdust_seed
#endif
#ifdef HYDRO
  real(kind=8)::mgas,dgas,dseed,mass_frac
#endif
  logical::ok

  associate(r=>s%r,g=>s%g,m=>s%m,p=>s%sink,c=>s%c)
  ! Conversion factor from user units to cgs units
  call units(r,g,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3
  mseed=r%sink_mseed*M_sun/scale_m
  !---------------------------
  ! Flag sink formation sites
  !---------------------------
  c%form_sink=0
  ! Loop over peaks
  do j=1,c%npeak
     ilevel=c%peak_level(j)
     igrid=c%peak_grid(j)
     ind=c%peak_cell(j)
     dx=r%boxlen/2**ilevel
     vol=dx**ndim
     ok=.true.
     !-------------------------------------
     ! Add here all sink formation criteria
     !-------------------------------------
     if(c%saddle_threshold>0)then
        if(c%ind_halo(j).NE.j+c%npeak_cum(g%myid-1))ok=.false.
     endif
     if(c%relevance(j)<=c%relevance_threshold)ok=.false.
     if(c%clump_mass(j)<=c%mass_threshold)ok=.false.
     if(c%nsink(j)>0)ok=.false.
     if(r%rho_type_sink==1)then
        if(c%particle_mass(j)>0)then
           purity=c%npart(j)*g%mp_min/c%particle_mass(j)
           if(purity<=c%purity_threshold)ok=.false.
        endif
        if(c%npart(j)==0)ok=.false.
     endif
#ifdef HYDRO
     dgas=m%uold(ind,1,igrid)*scale_nH
     if(dgas<=r%sink_nstar_frac*r%n_star)ok=.false.
     mgas=m%uold(ind,1,igrid)*vol
     if(mseed>0.75*mgas)ok=.false.
#endif
     ! Set sink formation flag
     if(ok)c%form_sink(j)=1
  end do

#if NDIM==3 && defined(HYDRO) && defined(GRAV) && !defined(_CUDA)
   !---------------------------------------------------------------
   ! Compute local gas properties for virial and contraction checks
   !---------------------------------------------------------------
  if(r%sink_virial_check.or.r%sink_require_contraction)call apply_sink_clump_checks(s)
#endif

  !--------------------------
  ! Create new sink particles
  !--------------------------
  nsink_loc=0
  msink_loc=0.0d0
  ! Loop over peaks
  do j=1,c%npeak
     if(c%form_sink(j).eq.1)then
        ilevel=c%peak_level(j)
        igrid=c%peak_grid(j)
        ind=c%peak_cell(j)
        dx=r%boxlen/2**ilevel
        vol=dx**ndim
        nsink_loc=nsink_loc+1
        p%npart=p%npart+1
        if(p%npart>r%nsinkmax)then
           write(*,*)'Not enough memory for sink particle'
           write(*,*)'Increase nsinkmax in the namelist'
#ifndef WITHOUTMPI
           call MPI_ABORT(MPI_COMM_WORLD,1,info)
#endif
           stop
        endif
        if(allocated(p%phip))p%phip(p%npart)=0.0
        ! Compute sink particle position from peak position
        p%xp(p%npart,1)=c%peak_com(j,1)
        p%xp(p%npart,2)=c%peak_com(j,2)
        p%xp(p%npart,3)=c%peak_com(j,3)
        do idim=1,ndim
           if(r%periodic(idim))then
              if(p%xp(p%npart,idim)< 0.0d0           )p%xp(p%npart,idim)=p%xp(p%npart,idim)+r%box_size(idim)
              if(p%xp(p%npart,idim)>=r%box_size(idim))p%xp(p%npart,idim)=p%xp(p%npart,idim)-r%box_size(idim)
           endif
        end do
        ! Compute sink particle velocity from peak velocity
        p%vp(p%npart,1)=c%peak_vel(j,1)-c%peak_acc(j,1)*0.5d0*g%dtnew(c%peak_level(j))
        p%vp(p%npart,2)=c%peak_vel(j,2)-c%peak_acc(j,2)*0.5d0*g%dtnew(c%peak_level(j))
        p%vp(p%npart,3)=c%peak_vel(j,3)-c%peak_acc(j,3)*0.5d0*g%dtnew(c%peak_level(j))
        ! Set initial angular momentum to almost zero
        p%jp(p%npart,1)=0.0d0
        p%jp(p%npart,2)=0.0d0
        p%jp(p%npart,3)=1.0d-20
        ! Compute sink particle old force from peak acceleration
        p%fp(p%npart,1)=c%peak_acc(j,1)
        p%fp(p%npart,2)=c%peak_acc(j,2)
        p%fp(p%npart,3)=c%peak_acc(j,3)
        ! Compute sink particle mass
        p%mp(p%npart)=0
#ifdef HYDRO
        p%mp(p%npart)=mseed
        dseed=mseed/vol
        mass_frac=1.0d0-dseed/m%uold(ind,1,igrid)
#if NFLUID>0
        ! Dust taken with the seed (removed by the scaling of uold below)
        mdust_seed=0.0d0
        do ifluid=1,nfluid
           p%mdp(p%npart,ifluid)=m%uold(ind,irhomf(ifluid),igrid)*dseed/m%uold(ind,1,igrid)*vol
           mdust_seed=mdust_seed+p%mdp(p%npart,ifluid)
        end do
        p%mp(p%npart)=p%mp(p%npart)+mdust_seed
        msink_loc=msink_loc+mdust_seed
#endif
        m%uold(ind,1:nvar,igrid)=m%uold(ind,1:nvar,igrid)*mass_frac
        msink_loc=msink_loc+mseed
#endif
        ! Compute sink particle birth time using proper time
        p%tp(p%npart)=g%texp
        ! Set merging time to -1000
        p%tm(p%npart)=-1000
        ! Set merging id to 0
        p%idm(p%npart)=0
        ! Compute level
        p%levelp(p%npart)=ilevel
     endif
  end do
  p%tailp(r%nlevelmax)=p%tailp(r%nlevelmax)+nsink_loc

  !---------------------------------------------------------
  ! Compute number of new sinks across all CPUs.
  !---------------------------------------------------------
  nsink_cpu=0
  nsink_cpu(g%myid)=nsink_loc
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(nsink_cpu,nsink_cpu_tot,g%ncpu,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  nsink_cpu=nsink_cpu_tot
#endif
  nsink_cum=0
  do icpu=1,g%ncpu
     nsink_cum(icpu)=nsink_cum(icpu-1)+int(nsink_cpu(icpu),kind=8)
  end do

  !--------------------------------------
  ! Compute new sink particle index
  !--------------------------------------
  do i=1,nsink_loc
     p%idp(p%npart-nsink_loc+i)=p%npart_tot+nsink_cum(g%myid-1)+i
  end do
  p%npart_tot=p%npart_tot+nsink_cum(g%ncpu)

  if(g%myid==1)write(*,'(" Formed",I11,"  new sinks for a total of ",I0)')int(nsink_cum(g%ncpu),kind=4),int(p%npart_tot,kind=4)

  end associate
#endif

end subroutine sink_formation
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine m_sink_formation_site(pst)
  use amr_parameters, only: flen
  use mdl_module, only: mdl_wtime
  use ramses_commons, only: pst_t
#ifdef GRAV
  use rho_fine_module, only: m_rho_fine
#endif
  implicit none
  type(pst_t)::pst
  !----------------------------------------------------------------------
  ! This is the master routine for the RAMSES sink formation sites finder
  !----------------------------------------------------------------------

#if NDIM==3 && defined(GRAV)

  associate(r=>pst%s%r,g=>pst%s%g,mdl=>pst%s%mdl,p=>pst%s%p,star=>pst%s%star)

  !--------------------------------------------------------------
  ! Compute rho from gas density or dark matter or star particles
  !--------------------------------------------------------------
  call m_rho_fine(pst,r%levelmin,r%rho_type_sink)

  !----------------------------------------------
  ! Find relevant peak patches as formation sites
  !----------------------------------------------
  call r_sink_clump(pst,r%levelmin,1)

  end associate
#endif

end subroutine m_sink_formation_site
!################################################################
!################################################################
!################################################################
!################################################################
recursive subroutine r_sink_clump(pst,ilevel,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::ilevel

  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_SINK_CLUMP,pst%iUpper+1,input_size,0,ilevel)
     call r_sink_clump(pst%pLower,ilevel,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
#ifdef _CUDA
     call gpu_sink_clump(pst%s)
#else
     call sink_clump(pst%s)
#endif
  endif

end subroutine r_sink_clump
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine sink_clump(s)
  use ramses_commons, only: ramses_t
  use clump_finder_module
  use clump_merger_module
  implicit none
  type(ramses_t)::s

#if NDIM==3 && defined(GRAV)

  !-----------------------------------------------
  ! Load clump finder parameters in clump object.
  !-----------------------------------------------
  s%c%relevance_threshold = s%r%sink_relevance_threshold
  s%c%density_threshold = s%r%sink_density_threshold
  s%c%saddle_threshold = s%r%sink_saddle_threshold
  s%c%mass_threshold = s%r%sink_mass_threshold
  s%c%purity_threshold = s%r%sink_purity_threshold
  s%c%fraction_threshold = s%r%sink_fraction_threshold
  !----------------------------------------------------------------------
  ! Count and collect all cells above the prescribed density threshold.
  ! We call these cell test particles for the watershed algorithm.
  !----------------------------------------------------------------------
  call collect_test(s)
  if(s%c%ntest_tot==0)return
  !----------------------------------------------------------------------
  ! Count and collect all density peaks.
  ! We also compute for each test particle the coordinates of its
  ! densest neighbor.
  !----------------------------------------------------------------------
  call collect_peak(s)
  if(s%c%npeak_tot==0)return
  !----------------------------------------------------------------------
  ! Perform a segmentation of the density field using the watershed
  ! algorithm. We get well defined peak patches around each peak.
  ! As a result, each pair of neighboring peak patches are separated
  ! by their saddle surface.
  !----------------------------------------------------------------------
  call collect_patch(s)
  !----------------------------------------------------------------------
  ! Allocate all peak patch based arrays
  !----------------------------------------------------------------------
  call allocate_peak_patch_arrays(s)
  !----------------------------------------------------------------------
  ! We compute the densest saddle point and its corresponding
  ! neighboring peak.
  !----------------------------------------------------------------------
  call collect_saddle(s)
  !----------------------------------------------------------------------
  ! Merge peaks based on a relevance criterion.
  ! Peaks that are due to random noise fluctuations or peaks that
  ! have similar peak density values are merged into relevant peaks
  !----------------------------------------------------------------------
  call merge_clumps(s,'relevance')
  !----------------------------------------------------------------------
  ! Compute relevant peak properties such as mass and number of cells
  !----------------------------------------------------------------------
  call compute_clump_properties(s,s%r%rho_type_sink)
  !----------------------------------------------------------------------
  ! Compute additional particle-based clump properties.
  !----------------------------------------------------------------------
  if(s%r%part)then
     call particle_peak_id(s,s%p)
     if(s%r%rho_type_sink.eq.1)then
        call particle_clump_properties(s,s%p)
     endif
  endif
  if(s%r%star)then
     call particle_peak_id(s,s%star)
     if(s%r%rho_type_sink.eq.2)then
        call particle_clump_properties(s,s%star)
     endif
  endif
  !----------------------------------------------------------------------
  ! Merge all neighboring peak-patches above the prescribed density
  ! threshold into halo-patches, if their saddle point density is larger
  ! that the prescribed saddle density threshold.
  ! Global halo-patch ids are stored into flag1 for possible later use.
  !----------------------------------------------------------------------
  if(s%c%saddle_threshold>0)then
     call merge_clumps(s,'saddleden')
  endif
  !---------------------------------------------
  ! Reset sink position to peak position
  ! Count sinks in each clump hierarchically.
  !---------------------------------------------
  call particle_peak_id(s,s%sink)
  call sink_in_peak(s,s%r%sink_recenter_on_peak,.true.)

#endif
end subroutine sink_clump
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine sink_in_peak(s,reset_sink_pos,count_sink)
  use ramses_commons, only: ramses_t
  use clump_merger_module
  use cache_commons, only: msg_sink_clump,msg_saddle_clump
  use cache
  implicit none
  type(ramses_t)::s
  logical::count_sink,reset_sink_pos

  integer::i,ipart,peak_nr,ilev,ipeak,jpeak,idim
  integer(kind=8)::global_peak_id,merge_to
  type(msg_sink_clump)::dummy_sink_clump

  associate(r=>s%r,g=>s%g,m=>s%m,c=>s%c,p=>s%sink,mdl=>s%mdl)

  !--------------------------------------------
  ! Sort particles according to global clump id
  !--------------------------------------------
  do ipart=1,p%npart
     p%sortp(ipart)=ipart
     p%workp(ipart)=p%pid(ipart)
  end do
  call quick_sort_int_int(p%workp(1),p%sortp(1),p%npart)

  !-------------------------------------
  ! Reset sink position to peak position
  !-------------------------------------
  if(reset_sink_pos)then
     call open_cache_clump(mdl, c, pack_size=storage_size(dummy_sink_clump)/32, &
          pack=pack_fetch_sink, unpack=unpack_fetch_sink)
     do i=1+p%norphan_peak,p%npart
        ipart=p%sortp(i)
        global_peak_id=p%workp(i)
        call get_peak(s,global_peak_id,peak_nr,fetch_cache=.true.,flush_cache=.false.)
        ! Compute sink particle position from peak position
        p%xp(ipart,1)=c%peak_com(peak_nr,1)
        p%xp(ipart,2)=c%peak_com(peak_nr,2)
        p%xp(ipart,3)=c%peak_com(peak_nr,3)
        do idim=1,ndim
           if(r%periodic(idim))then
              if(p%xp(ipart,idim)< 0.0d0           )p%xp(ipart,idim)=p%xp(ipart,idim)+r%box_size(idim)
              if(p%xp(ipart,idim)>=r%box_size(idim))p%xp(ipart,idim)=p%xp(ipart,idim)-r%box_size(idim)
           endif
        end do
        ! Compute sink particle velocity from peak velocity
        p%vp(ipart,1)=c%peak_vel(peak_nr,1)-c%peak_acc(peak_nr,1)*0.5d0*g%dtnew(c%peak_level(peak_nr))
        p%vp(ipart,2)=c%peak_vel(peak_nr,2)-c%peak_acc(peak_nr,2)*0.5d0*g%dtnew(c%peak_level(peak_nr))
        p%vp(ipart,3)=c%peak_vel(peak_nr,3)-c%peak_acc(peak_nr,3)*0.5d0*g%dtnew(c%peak_level(peak_nr))
        ! Compute sink particle old force from peak acceleration
        p%fp(ipart,1)=c%peak_acc(peak_nr,1)
        p%fp(ipart,2)=c%peak_acc(peak_nr,2)
        p%fp(ipart,3)=c%peak_acc(peak_nr,3)
     end do
     call close_cache(mdl)
  endif

  !------------------------------------
  ! Count sink particles in each halo
  !------------------------------------
  if(count_sink)then
     ! Count sinks in each peak
     c%nsink=0
     call open_cache_clump(mdl, c, pack_size=storage_size(dummy_sink_clump)/32, &
          init=init_flush_sink, flush=pack_flush_sink, combine=unpack_flush_sink)
     do i=1+p%norphan_peak,p%npart
        global_peak_id=p%workp(i)
        call get_peak(s,global_peak_id,peak_nr,fetch_cache=.false.,flush_cache=.true.)
        c%nsink(peak_nr)=c%nsink(peak_nr)+1
     end do
     call close_cache(mdl)
     ! Count sinks hierarchically in each halo
     if(c%saddle_threshold>0)then
        do ilev=0,c%merge_levelmax
           call open_cache_clump(mdl, c, pack_size=storage_size(dummy_sink_clump)/32, &
                init=init_flush_sink, flush=pack_flush_sink, combine=unpack_flush_sink)
           do ipeak=1,c%npeak
              if(c%lev_peak(ipeak)==ilev)then
                 merge_to=c%new_peak(ipeak)
                 if(merge_to.NE.ipeak+c%npeak_cum(g%myid-1))then
                    call get_peak(s,merge_to,jpeak,flush_cache=.true.,fetch_cache=.false.)
                    c%nsink(jpeak)=c%nsink(jpeak)+c%nsink(ipeak)
                 endif
              endif
           end do
           call close_cache(mdl)
        end do
     endif
  endif

  end associate

end subroutine sink_in_peak
!################################################################
!################################################################
!################################################################
!################################################################
subroutine pack_fetch_sink(c,local_peak_id,msg_size,msg_array)
  use amr_parameters, only: ndim
  use clfind_commons, only: clump_t
  use cache_commons, only: msg_sink_clump
  type(clump_t)::c
  integer::local_peak_id
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array

  type(msg_sink_clump)::msg

  msg%lev = c%peak_level(local_peak_id)
  msg%pos(1:ndim) = c%peak_com(local_peak_id,1:ndim)
  msg%vel(1:ndim) = c%peak_vel(local_peak_id,1:ndim)
  msg%acc(1:ndim) = c%peak_acc(local_peak_id,1:ndim)

  msg_array=transfer(msg,msg_array)

end subroutine pack_fetch_sink
!################################################################
!################################################################
!################################################################
!################################################################
subroutine unpack_fetch_sink(c,local_peak_id,msg_size,msg_array)
  use amr_parameters, only: ndim
  use clfind_commons, only: clump_t
  use cache_commons, only: msg_sink_clump
  type(clump_t)::c
  integer::local_peak_id
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array

  type(msg_sink_clump)::msg

  msg=transfer(msg_array,msg)

  c%peak_level(local_peak_id)=msg%lev
  c%peak_com(local_peak_id,1:ndim)=msg%pos(1:ndim)
  c%peak_vel(local_peak_id,1:ndim)=msg%vel(1:ndim)
  c%peak_acc(local_peak_id,1:ndim)=msg%acc(1:ndim)

end subroutine unpack_fetch_sink
!################################################################
!################################################################
!################################################################
!################################################################
subroutine init_flush_sink(c,local_peak_id)
  use clfind_commons, only: clump_t
  type(clump_t)::c
  integer::local_peak_id

  c%nsink(local_peak_id)=0

end subroutine init_flush_sink
!################################################################
!################################################################
!################################################################
!################################################################
subroutine pack_flush_sink(c,local_peak_id,msg_size,msg_array)
  use clfind_commons, only: clump_t
  use cache_commons, only: msg_sink_clump
  type(clump_t)::c
  integer::local_peak_id
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array

  type(msg_sink_clump)::msg

  msg%lev=c%nsink(local_peak_id)

  msg_array=transfer(msg,msg_array)

end subroutine pack_flush_sink
!################################################################
!################################################################
!################################################################
!################################################################
subroutine unpack_flush_sink(c,local_peak_id,msg_size,msg_array)
  use clfind_commons, only: clump_t
  use cache_commons, only: msg_sink_clump
  type(clump_t)::c
  integer::local_peak_id
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array

  type(msg_sink_clump)::msg

  msg=transfer(msg_array,msg)

  c%nsink(local_peak_id)=c%nsink(local_peak_id)+msg%lev

end subroutine unpack_flush_sink
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
#if NDIM==3 && defined(HYDRO) && defined(GRAV) && !defined(_CUDA)
subroutine apply_sink_clump_checks(s)
  use ramses_commons, only: ramses_t
  use clump_merger_module, only: compute_core_clump_criteria
#ifndef WITHOUTMPI
  use mpi
#endif
  implicit none
  type(ramses_t) :: s
  logical :: candidate(s%c%npeak)
  real(kind=8) :: gas_centres(s%c%npeak,3),virial_volume(s%c%npeak)
  integer :: any_candidates
#ifndef WITHOUTMPI
  integer :: local_candidates,info
#endif

  associate(c=>s%c,r=>s%r)
  ! Use only eligible sink candidates
  candidate=c%form_sink(1:c%npeak)==1
  any_candidates=merge(1,0,any(candidate))
#ifndef WITHOUTMPI
  local_candidates=any_candidates
  call MPI_ALLREDUCE(local_candidates,any_candidates,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
#endif
  if(any_candidates==0)return

  !-------------------------------------
  ! Compute virial and contraction terms
  !-------------------------------------
  call compute_core_clump_criteria(s,r%rho_type_sink,mode='sink',candidate_mask=candidate, &
       check_contraction=r%sink_require_contraction,gas_centres=gas_centres, &
       virial_volume=virial_volume,check_virial=r%sink_virial_check)
  ! Reject non-contracting clumps
  if(r%sink_require_contraction)then
     where(.not.c%contracting(1:c%npeak))c%form_sink(1:c%npeak)=0
  endif

  if(.not.r%sink_virial_check)return
  if(r%sink_virial_surface_terms)then
     ! Improve the virial criterion with surface terms
     call apply_sink_virial_faces(s,gas_centres,virial_volume)
  else
     where(virial_volume>=0d0)c%form_sink(1:c%npeak)=0
  endif
  end associate
end subroutine apply_sink_clump_checks

subroutine apply_sink_virial_faces(s,gas_centres,virial_volume)
  use ramses_commons, only: ramses_t
  use clump_merger_module, only: get_peak,clump_cell_position
  use cache, only: open_cache,open_cache_clump,close_cache
  implicit none
  type(ramses_t) :: s
  real(kind=8), intent(in) :: gas_centres(:,:),virial_volume(:)
  integer :: cell_entry,grid_index,cell_in_grid,level,peak_slot,peak
  integer(kind=8) :: clump_id
  real(kind=8) :: dx,density,pressure,position(3),velocity(3),field(3),face_balance
  ! MPI communication
  type(sink_virial_peak) :: peak_message
  type(sink_virial_grid) :: grid_message

  associate(r=>s%r,m=>s%m,c=>s%c,mdl=>s%mdl)
  allocate(virial_peaks(c%npeak_max))
  ! Initialise clump properties for the surface integration
  do peak=1,c%npeak
     virial_peaks(peak)%candidate=c%form_sink(peak)==1
     virial_peaks(peak)%peak_position=c%peak_pos(peak,1:3)
     virial_peaks(peak)%centre=gas_centres(peak,:)
     virial_peaks(peak)%balance=virial_volume(peak)
  end do

  ! Clump shared between MPI ranks
  call open_cache_clump(mdl,c,storage_size(peak_message)/32, &
       pack=pack_virial_peak,unpack=unpack_virial_reference, &
       init=init_virial_peak,flush=pack_virial_peak,combine=combine_virial_peak)
  ! Neighbouring AMR cells between MPI ranks
  call open_cache(mdl,m,storage_size(grid_message)/32, &
       pack=pack_virial_grid,unpack=unpack_virial_grid)

  ! Loop over locally selected clump cells
  do cell_entry=1,c%ntest
     grid_index=c%grid(cell_entry)
     cell_in_grid=c%cell(cell_entry)
     clump_id=m%flag2(cell_in_grid,grid_index)
     if(clump_id==0)cycle
     ! find peak properties skipping non-candidates
     call get_peak(s,clump_id,peak_slot,flush_cache=.true.,fetch_cache=.true.)
     if(.not.virial_peaks(peak_slot)%candidate)cycle

     level=c%level(cell_entry)
     dx=r%boxlen/2d0**level
     associate(state=>virial_peaks(peak_slot))
     call clump_cell_position(r,m,grid_index,cell_in_grid,dx,state%peak_position,position)
     call read_virial_gas(r,m,grid_index,cell_in_grid,density,velocity,pressure,field)
     call accumulate_virial_faces(s,grid_index,cell_in_grid,level,clump_id,dx, &
          position-state%centre,pressure,field,face_balance)
     ! Correcting virial state with surface
     state%balance=state%balance+face_balance
     end associate
  end do
  call close_cache(mdl)

  do peak=1,c%npeak
     associate(state=>virial_peaks(peak))
     if(state%balance>=0d0)then
        c%form_sink(peak)=0
     endif
     end associate
  end do
  deallocate(virial_peaks)
  end associate
end subroutine apply_sink_virial_faces

subroutine accumulate_virial_faces(s,grid_index,cell_in_grid,level,clump_id,dx,position, &
     pressure,field,balance)
  use ramses_commons, only: ramses_t
  use nbors_utils, only: get_parent_cell
#ifndef WITHOUTMPI
  use mpi, only: MPI_ABORT,MPI_COMM_WORLD                                                           !<=========================
#endif
  implicit none
  type(ramses_t) :: s
  integer, intent(in) :: grid_index,cell_in_grid,level
  integer(kind=8), intent(in) :: clump_id
  real(kind=8), intent(in) :: dx,position(3),pressure,field(3)
  real(kind=8), intent(out) :: balance
  integer :: axis,side,neighbor_grid,neighbor_cell,subface
#ifdef MHD
  integer :: lower_face,upper_face
#endif
  integer :: transverse(2)
  integer(kind=8) :: cell_key(3),neighbor_key(0:3),fine_key(0:3),lower,upper
  real(kind=8) :: face_position(3),subface_position(3),normal_field,area
  real(kind=8) :: neigh_area,neigh_weight
#ifndef WITHOUTMPI
  integer :: info                                                                                   !<=========================
#endif

  associate(r=>s%r,m=>s%m)
  balance=0d0
  ! Store cell coordinates
  do axis=1,3
     cell_key(axis)=2_8*m%grid(grid_index)%ckey(axis)+ibits(cell_in_grid-1,axis-1,1)
  end do

  do axis=1,3
     transverse=[mod(axis,3)+1,mod(axis+1,3)+1]
     lower=m%box_ckey_min(axis,level+1)
     upper=m%box_ckey_max(axis,level+1)
     do side=-1,1,2
#ifdef MHD
        lower_face=axis
        upper_face=axis+3
        if(side==1)then
           lower_face=axis+3
           upper_face=axis
        endif
        normal_field=m%bold(cell_in_grid,lower_face,grid_index)
#else
        normal_field=0d0
#endif
        face_position=position
        face_position(axis)=face_position(axis)+side*0.5d0*dx
        area=dx**2
        neighbor_key(0)=level+1
        neighbor_key(1:3)=cell_key
        neighbor_key(axis)=neighbor_key(axis)+side

        ! Boundary check
        if(neighbor_key(axis)<lower.or.neighbor_key(axis)>=upper)then
           if(r%periodic(axis))then
              neighbor_key(axis)=lower+modulo(neighbor_key(axis)-lower,upper-lower)
           else
              ! Use the interior gas state and stored normal field at a physical boundary.
              call add_face(0,0,0d0,area,face_position,normal_field)
              cycle
           endif
        endif

        call get_parent_cell(s,neighbor_key,neighbor_grid,neighbor_cell, &
             flush_cache=.false.,fetch_cache=.true.)
        !------------------------------------------------------------------
        ! Three cases: neighbour at refinement level l-1, l+1 or l
        !------------------------------------------------------------------
        ! Current cell is more refined
        if(neighbor_grid==0)then
           neigh_weight=1d0/3d0
           neigh_area=area
           if(level>r%levelmin)then
              neighbor_key(0)=level
              neighbor_key(1:3)=neighbor_key(1:3)/2
              call get_parent_cell(s,neighbor_key,neighbor_grid,neighbor_cell, &
                   flush_cache=.false.,fetch_cache=.true.)
           endif
           call add_face(neighbor_grid,neighbor_cell,neigh_weight,neigh_area, &
                face_position,normal_field)

        ! Neighbouring cell is more refined
        else if(m%grid(neighbor_grid)%refined(neighbor_cell))then
           neigh_weight=2d0/3d0
           neigh_area=area/4d0

           ! Loop over the four subfaces
           do subface=0,3
              fine_key(0)=level+2
              fine_key(1:3)=2*neighbor_key(1:3)
              fine_key(axis)=fine_key(axis)+(1-side)/2
              fine_key(transverse(1))=fine_key(transverse(1))+ibits(subface,0,1)
              fine_key(transverse(2))=fine_key(transverse(2))+ibits(subface,1,1)

              subface_position=face_position
              subface_position(transverse(1))=face_position(transverse(1)) &
                   +(2*ibits(subface,0,1)-1)*0.25d0*dx
              subface_position(transverse(2))=face_position(transverse(2)) &
                   +(2*ibits(subface,1,1)-1)*0.25d0*dx

              call get_parent_cell(s,fine_key,neighbor_grid,neighbor_cell, &
                   flush_cache=.false.,fetch_cache=.true.)
#ifdef MHD
              if(neighbor_grid>0)normal_field=m%bold(neighbor_cell,upper_face,neighbor_grid)
#endif
              call add_face(neighbor_grid,neighbor_cell,neigh_weight,neigh_area, &
                   subface_position,normal_field)
           end do

        ! Neighbouring cells are at the same refinement level
        else
           neigh_weight=0.5d0
           neigh_area=area
#ifdef MHD
           normal_field=0.5d0*(normal_field+m%bold(neighbor_cell,upper_face,neighbor_grid))
#endif
           call add_face(neighbor_grid,neighbor_cell,neigh_weight,neigh_area, &
                face_position,normal_field)
        endif
     end do
  end do
  end associate

contains

  subroutine add_face(grid,cell,neighbor_weight,face_area,lever_arm,b_normal)
    !-------------------------------------------------------------------------
    ! Given a cell in a clump, compute and accumulate the thermal and magnetic
    ! surface virial contributions across a face or subface, excluding
    ! internal clump interfaces.
    !-------------------------------------------------------------------------
    integer, intent(in) :: grid,cell
    real(kind=8), intent(in) :: neighbor_weight,face_area,lever_arm(3),b_normal
    real(kind=8) :: face_pressure,neighbor_pressure
#ifdef MHD
    real(kind=8) :: face_field(3)
#endif
    real(kind=8) :: neighbor_density,neighbor_velocity(3),neighbor_field(3)

    face_pressure=pressure
#ifdef MHD
    face_field=field
#endif
    if(grid==0)then
       if(neighbor_weight>0d0)then
          write(*,*) 'ERROR: Missing neighbour in virial surface integration'
#ifndef WITHOUTMPI
          call MPI_ABORT(MPI_COMM_WORLD,1,info)
#endif
          error stop 1                                                                              !<=========================
       endif
    else
       if(s%m%grid(grid)%refined(cell))then
          write(*,*) 'ERROR: Non-leaf neighbour in virial surface integration'
#ifndef WITHOUTMPI
          call MPI_ABORT(MPI_COMM_WORLD,1,info)
#endif
          error stop 1                                                                              !<=========================
       endif
       ! Internal interface: the cell belongs to the same clump
       if(s%m%flag2(cell,grid)==clump_id)return
       call read_virial_gas(s%r,s%m,grid,cell,neighbor_density,neighbor_velocity, &
            neighbor_pressure,neighbor_field)
       face_pressure=pressure+neighbor_weight*(neighbor_pressure-pressure)
#ifdef MHD
       face_field=field+neighbor_weight*(neighbor_field-field)
#endif
    endif
#ifdef MHD
    face_field(axis)=b_normal
    balance=balance+side*face_area*(dot_product(face_field,lever_arm)*b_normal &
         -(face_pressure+0.5d0*sum(face_field**2))*lever_arm(axis))
#else
    balance=balance-side*face_area*(face_pressure*lever_arm(axis))
#endif
  end subroutine add_face
end subroutine accumulate_virial_faces

subroutine read_virial_gas(r,m,grid,cell,density,velocity,pressure,field)
  use amr_commons, only: run_t,mesh_t
  use clump_merger_module, only: clump_thermal_pressure
  implicit none
  type(run_t), intent(in) :: r
  type(mesh_t), intent(in) :: m
  integer, intent(in) :: grid,cell
  real(kind=8), intent(out) :: density,velocity(3),pressure,field(3)
  real(kind=8) :: thermal_energy

  density=max(real(m%uold(cell,1,grid),kind=8),r%smallr)
  velocity=m%uold(cell,2:4,grid)/density
#ifdef MHD
  field=0.5d0*(m%bold(cell,1:3,grid)+m%bold(cell,4:6,grid))
#else
  field=0d0
#endif
  thermal_energy=m%uold(cell,5,grid)-0.5d0*density*sum(velocity**2) &
#ifdef MHD
       -0.5d0*sum(field**2) &
#endif
       -sum(m%uold(cell,6:5+virial_nener,grid))
  pressure=clump_thermal_pressure(r,density,thermal_energy)
end subroutine read_virial_gas

!---------------------------------------------------------------------------------------
! Helpers for MPI communications
! Follow the clump finder's MDL cache pattern (clump/clump_merger.f90).
! Fetch neighbouring grid data and sum virial surface terms on each clump's owning rank.
!---------------------------------------------------------------------------------------
subroutine pack_virial_peak(c,slot,msg_size,msg_array)
  use clfind_commons, only: clump_t
  implicit none
  type(clump_t) :: c
  integer :: slot,msg_size
  integer, optional :: msg_array(1:msg_size)

  msg_array=transfer(virial_peaks(slot),msg_array)
end subroutine pack_virial_peak

subroutine unpack_virial_reference(c,slot,msg_size,msg_array)
  use clfind_commons, only: clump_t
  implicit none
  type(clump_t) :: c
  integer :: slot,msg_size
  integer, optional :: msg_array(1:msg_size)
  type(sink_virial_peak) :: msg

  msg=transfer(msg_array,msg)
  virial_peaks(slot)=sink_virial_peak(peak_position=msg%peak_position, &
       centre=msg%centre,candidate=msg%candidate)
end subroutine unpack_virial_reference

subroutine init_virial_peak(c,slot)
  use clfind_commons, only: clump_t
  implicit none
  type(clump_t) :: c
  integer :: slot

  virial_peaks(slot)%balance=0d0
end subroutine init_virial_peak

subroutine combine_virial_peak(c,slot,msg_size,msg_array)
  use clfind_commons, only: clump_t
  implicit none
  type(clump_t) :: c
  integer :: slot,msg_size
  integer, optional :: msg_array(1:msg_size)
  type(sink_virial_peak) :: msg

  msg=transfer(msg_array,msg)
  associate(state=>virial_peaks(slot))
  state%balance=state%balance+msg%balance
  end associate
end subroutine combine_virial_peak

subroutine pack_virial_grid(mesh,grid,msg_size,msg_array)
  use amr_commons, only: mesh_t
  implicit none
  type(mesh_t) :: mesh
  integer :: grid,msg_size
  integer, optional :: msg_array(1:msg_size)
  type(sink_virial_grid) :: msg

  msg%patch=mesh%flag2(:,grid)
  msg%refined=mesh%grid(grid)%refined
  msg%hydro=mesh%uold(:,1:5+virial_nener,grid)
#ifdef MHD
  msg%field=mesh%bold(:,:,grid)
#endif
  msg_array=transfer(msg,msg_array)
end subroutine pack_virial_grid

subroutine unpack_virial_grid(mesh,grid,msg_size,msg_array,hash_key)
  use amr_commons, only: mesh_t
  implicit none
  type(mesh_t) :: mesh
  integer :: grid,msg_size
  integer, optional :: msg_array(1:msg_size)
  integer(kind=8) :: hash_key(0:3)
  type(sink_virial_grid) :: msg

  msg=transfer(msg_array,msg)
  mesh%grid(grid)%lev=hash_key(0)
  mesh%grid(grid)%ckey=hash_key(1:3)
  mesh%grid(grid)%refined=msg%refined
  mesh%flag2(:,grid)=msg%patch
  mesh%uold(:,1:5+virial_nener,grid)=msg%hydro
#ifdef MHD
  mesh%bold(:,:,grid)=msg%field
#endif
end subroutine unpack_virial_grid
#endif

end module sink_formation_module

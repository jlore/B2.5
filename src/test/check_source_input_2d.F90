! Isolated checks of the source reader and the actual b2xzdd masking.
! The first control record gives the masking switch, the boundary and
! balance settings, output_level_ornl and whether the mesh has an internal
! guard-cell pair. Each further record supplies time, call count, expected
! map scales and an optional live-map replacement for one source evaluation.
program check_source_input_2d
  use b2mod_types, only: R8
  use b2mod_input_profile, only: alloc_input_profile, dealloc_input_profile, source_input_2d
  use b2mod_time, only: tim
  use b2mod_indirect, only: region, on_closed_surface, cflags
  use carre_constants, only: CELLFLAG_TYPE, GRID_INTERNAL, GRID_GUARD, GRID_DEAD
  use tradui_constants, only: GRID_N_CELLFLAGS
  use b2mod_output_ornl, only: output_level_ornl
  use b2mod_boundary_namelist, only: boundary_namelist, nbc, core_boundary, bc_list_size, bc_list_x, bc_list_y
  use b2mod_sources, only: ext_sna, ext_smo, ext_she, ext_shi, ext_sch, ext_sne
  use b2mod_balance, only: balance_netcdf, ext_sna0to1, ext_smo0to3, ext_she0to3, ext_shi0to3
  implicit none
  integer, parameter :: nx=3, ny=2, ns=3
  real(kind=R8), parameter :: poison=9876.5_R8
  real(kind=R8) :: sna0(-1:nx,-1:ny,0:1,0:ns-1), smo0(-1:nx,-1:ny,0:3,0:ns-1)
  real(kind=R8) :: she0(-1:nx,-1:ny,0:3), shi0(-1:nx,-1:ny,0:3), sch0(-1:nx,-1:ny,0:3), sne0(-1:nx,-1:ny,0:1)
  real(kind=R8) :: expected_heat(-1:nx,-1:ny), expected_particles(-1:nx,-1:ny,0:ns-1)
  real(kind=R8) :: heat_scale, particle_scale, live_scale
  integer :: ios, nc, mask, ix, iy, is, nchecks, internal
  logical :: guard(-1:nx,-1:ny)

  open(unit=10,file='fixture.control',status='old',action='read')
  read(10,*) mask, boundary_namelist, balance_netcdf, output_level_ornl, internal
  allocate(region(-1:nx,-1:ny,0:2),on_closed_surface(-1:nx,-1:ny))
  allocate(cflags(-1:nx,-1:ny,GRID_N_CELLFLAGS))
  ! Guard cells surround the mesh. Optionally add an internal guard-cell
  ! pair, as between the halves of a double-null mesh.
  guard = .false.
  guard(-1,:) = .true.
  guard(nx,:) = .true.
  guard(:,-1) = .true.
  guard(:,ny) = .true.
  if (internal.ne.0) guard(1:2,:) = .true.
  cflags = 0
  cflags(:,:,CELLFLAG_TYPE) = GRID_INTERNAL
  where (guard) cflags(:,:,CELLFLAG_TYPE) = GRID_GUARD
  region = 1
  region(0,0,0) = 0
  cflags(0,0,CELLFLAG_TYPE) = GRID_DEAD
  on_closed_surface = .false.
  on_closed_surface(1,-1) = .true.
  nbc = 1
  core_boundary = .false.
  core_boundary(1) = .true.
  bc_list_size = 0
  bc_list_size(1) = 1
  bc_list_x(1,1) = 1
  bc_list_y(1,1) = -1
  allocate(ext_sna(-1:nx,-1:ny,0:ns-1),ext_smo(-1:nx,-1:ny,0:ns-1))
  allocate(ext_she(-1:nx,-1:ny),ext_shi(-1:nx,-1:ny),ext_sch(-1:nx,-1:ny),ext_sne(-1:nx,-1:ny))
  allocate(ext_sna0to1(-1:nx,-1:ny,0:1,0:ns-1),ext_smo0to3(-1:nx,-1:ny,0:3,0:ns-1))
  allocate(ext_she0to3(-1:nx,-1:ny,0:3),ext_shi0to3(-1:nx,-1:ny,0:3))
  call alloc_input_profile(nx,ny,ns)

  nchecks = 0
  do
    read(10,*,iostat=ios) tim, nc, heat_scale, particle_scale, live_scale
    if (ios.lt.0) exit
    call xertst(ios.eq.0,'FIXTURE: invalid control row')
    if (live_scale.ne.0.0_R8) call replace_live_maps(live_scale)

    ! Nonzero values in every coefficient expose any retained workspace,
    ! including coefficients of source types not supplied by these maps.
    sna0 = poison
    smo0 = poison
    she0 = poison
    shi0 = poison
    sch0 = poison
    sne0 = poison
    ext_sna = poison
    ext_smo = poison
    ext_she = poison
    ext_shi = poison
    ext_sch = poison
    ext_sne = poison
    ext_sna0to1 = poison
    ext_smo0to3 = poison
    ext_she0to3 = poison
    ext_shi0to3 = poison
    call source_input_2d(nx,ny,ns,sna0,smo0,she0,shi0,sch0,sne0,nc,.true.)

    ! Each cell and species has a distinct integer value in the maps,
    ! guard cells included. These checks detect transposition, species
    ! mixing and unintended source scaling. No source may remain in a
    ! guard cell.
    do iy=-1,ny
      do ix=-1,nx
        expected_heat(ix,iy) = heat_scale*map_value(ix,iy,0)
        do is=0,ns-1
          expected_particles(ix,iy,is) = particle_scale*map_value(ix,iy,100*(is+1))
        enddo
      enddo
    enddo
    where (guard) expected_heat = 0.0_R8
    do is=0,ns-1
      where (guard) expected_particles(:,:,is) = 0.0_R8
    enddo
    ! The dead cell is masked from switch value 1. The core boundary cell
    ! masked from value 2 is a guard cell, which is zero in any case.
    if (mask.ge.1) then
      expected_heat(0,0) = 0.0_R8
      expected_particles(0,0,:) = 0.0_R8
    endif
    call xertst(all(she0(:,:,0).eq.expected_heat),'FIXTURE: heat map mismatch')
    call xertst(all(sna0(:,:,0,:).eq.expected_particles),'FIXTURE: particle map mismatch')
    call xertst(all(she0(:,:,1:3).eq.0.0_R8),'FIXTURE: heat coefficients not cleared')
    call xertst(all(sna0(:,:,1,:).eq.0.0_R8),'FIXTURE: particle coefficients not cleared')
    call xertst(all(smo0.eq.0.0_R8),'FIXTURE: momentum not cleared')
    call xertst(all(shi0.eq.0.0_R8),'FIXTURE: ion heat not cleared')
    call xertst(all(sch0.eq.0.0_R8),'FIXTURE: charge not cleared')
    call xertst(all(sne0.eq.0.0_R8),'FIXTURE: electron particles not cleared')
    call xertst(all(ext_she.eq.expected_heat),'FIXTURE: heat diagnostic mismatch')
    call xertst(all(ext_sna.eq.expected_particles),'FIXTURE: particle diagnostic mismatch')
    call xertst(all(ext_smo.eq.0.0_R8).and.all(ext_shi.eq.0.0_R8),'FIXTURE: extra diagnostic sources')
    call xertst(all(ext_sch.eq.0.0_R8).and.all(ext_sne.eq.0.0_R8),'FIXTURE: extra charge diagnostics')
    if (balance_netcdf.ne.0) then
      call xertst(all(ext_sna0to1.eq.sna0),'FIXTURE: particle balance mismatch')
      call xertst(all(ext_smo0to3.eq.smo0),'FIXTURE: momentum balance mismatch')
      call xertst(all(ext_she0to3.eq.she0),'FIXTURE: heat balance mismatch')
      call xertst(all(ext_shi0to3.eq.shi0),'FIXTURE: ion heat balance mismatch')
    else
      call xertst(all(ext_sna0to1.eq.poison).and.all(ext_smo0to3.eq.poison),'FIXTURE: inactive balance changed')
      call xertst(all(ext_she0to3.eq.poison).and.all(ext_shi0to3.eq.poison),'FIXTURE: inactive heat balance changed')
    endif
    nchecks = nchecks+1
    write(*,'(a,1x,i0,1x,4(es24.16,1x))') 'EXPECTED_TOTALS',nchecks,sum(expected_heat), &
      (sum(expected_particles(:,:,is)),is=0,ns-1)
  enddo
  close(10)
  call xertst(nchecks.gt.0,'FIXTURE: no evaluations')
  call dealloc_input_profile
  deallocate(region,on_closed_surface)
  deallocate(cflags)
  deallocate(ext_sna,ext_smo,ext_she,ext_shi,ext_sch,ext_sne)
  deallocate(ext_sna0to1,ext_smo0to3,ext_she0to3,ext_shi0to3)
  write(*,'(a,1x,i0)') 'PASS source_input_2d evaluations:',nchecks

contains

  real(kind=R8) function map_value(jx,jy,offset)
    ! Distinct integer that the map files hold for every cell.
    integer, intent(in) :: jx,jy,offset
    map_value = real(offset+jx+2+10*(jy+1),R8)
  end function map_value

  subroutine replace_live_maps(scale)
    ! Emulate a complete external map update between source evaluations.
    real(kind=R8), intent(in) :: scale
    integer :: jx,jy,js
    open(unit=11,file='live_heat.dat',status='replace',action='write')
    do jy=-1,ny
      write(11,*) (scale*map_value(jx,jy,0),jx=-1,nx)
    enddo
    close(11)
    open(unit=11,file='live_particles.dat',status='replace',action='write')
    do js=0,ns-1
      do jy=-1,ny
        write(11,*) (scale*map_value(jx,jy,100*(js+1)),jx=-1,nx)
      enddo
    enddo
    close(11)
  end subroutine replace_live_maps
end program check_source_input_2d

subroutine ipgeti(key,value)
  ! The fixture supplies only the mask switch; all other code, including
  ! b2xzdd and the controlled error path, comes from B2.5.
  implicit none
  character(len=*), intent(in) :: key
  integer, intent(inout) :: value
  call xertst(key.eq.'b2xzdd_zero_dead_and_core','FIXTURE: unexpected switch lookup')
  open(unit=12,file='fixture.control',status='old',action='read')
  read(12,*) value
  close(12)
end subroutine ipgeti

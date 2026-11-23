!=======================================================================
! BC-Canal.f90 -- continuously fed density current in a flat channel
!
! Derived from BC-Plumes.f90 (Schuch, Meiburg & Silvestrini 2021).
! Flat bottom (no IBM), no-slip at y=0, free-slip at y=Ly, periodic in z.
! The dense inflow enters through 0 <= y <= h_in at x=0.
!
! inflow_type = 0 : prescribed velocity profile + white noise at x=0
! inflow_type = 1 : recycling channel (pre-circulation) for x <= xlx_pi,
!                   a duct of height h_in (fluid above it is held at
!                   rest), constant flow rate, recycled at 2/3 of it.
!                   iin=1 starts it from profile + white noise,
!                   iin=2 reads ux,uy,uz from <datapath>/init/.
! inflow_type = 2 : synthetic turbulence at x=0, digital filter of Klein
!                   et al. (2003) with the exponential time correlation of
!                   Xie & Castro (2008) and the Lund et al. (1998) scaling.
!                   Target U, R11, R22, R33, R12 profiles for 0 <= y <= h_in
!                   are read from ./inflow_stats.txt (one line per y node:
!                   y U uu vv ww uv), e.g. from the periodic precursor.
!                   Integral scales df_lx (time, via U_b=1), df_ly, df_lz.
! Periodic x (nclx1=nclxn=0) : precursor duct, flow-rate forcing only.
!
! Settling velocity is assumed zero; scalar is no-flux at y=0 and y=Ly.
! Time-averaged 3D statistics are accumulated from itime >= istat0 and
! written to <datapath>/stats/.
!=======================================================================
module flow_type
  use decomp_2d
  !Geometry (kept for compatibility with the shared sources)
  real(mytype) :: x0ramp, y0ramp, layer, xlx_pi, xlx_pf, declramp
  real(mytype),dimension(:),allocatable :: ramp
  !Postprocessing
  integer :: nx_pi, nx_pf
  integer :: initstats1
  !Sponge Zone
  type(decomp_info) :: sponge_tyzplane
  real(mytype),dimension(:,:,:),allocatable :: sponge_ux1
  real(mytype),dimension(:,:,:,:),allocatable :: sponge_phi1
  !
  integer :: sponge_type, sponge_type2, sponge_init
  integer :: sponge_nt, nx_xref
  real(mytype) :: sponge_xloc, sponge_xref
  real(mytype),dimension(:),allocatable :: abs_coef_x, abs_coef2_x
  real(mytype),dimension(:),allocatable :: sponge_ux
  real(mytype),dimension(:,:),allocatable :: sponge_phi
  !Other
  integer,dimension(:),allocatable :: phi_type
  real(mytype),dimension(:),allocatable :: phi_clip
  !
  real(mytype),dimension(:,:),allocatable :: area_yz1, area_yzn
  !
  integer :: icrfile, file1, filen, ssfile
  integer :: comp_visu, comp_post
  logical :: flag_probes = .False.
  !Canal
  integer :: inflow_type, istat0, nacc, iplanes
  real(mytype) :: h_in, noise_in, delta_in
  !Digital-filter inflow (inflow_type = 2)
  real(mytype) :: df_lx, df_ly, df_lz
  integer :: df_ny, df_nfy, df_nfz
  integer(8) :: df_seed = 88172645463325252_8
  logical :: df_ready = .false.
  real(mytype),dimension(:,:),allocatable :: df_prof    !(df_ny, 5): U a11 a21 a22 a33
  real(mytype),dimension(:,:,:),allocatable :: df_psi   !(3, df_ny, nz)
  real(mytype),dimension(:),allocatable :: df_by, df_bz
  real(mytype),dimension(:,:,:),allocatable :: s_u, s_v, s_w, s_c, s_uu, s_vv, &
                                               s_ww, s_uv, s_cc, s_vc, s_uc
  !
end module flow_type

#include "cla_kinds.f90"
#include "cla.f90"

!********************************************************************
! Shape of the inflow: 1 below h_in, smooth tanh step of width delta_in
!********************************************************************
real(mytype) function inflow_shape(y)
  use decomp_2d, only : mytype
  use param, only : half, one
  use flow_type, only : h_in, delta_in
  implicit none
  real(mytype), intent(in) :: y
  inflow_shape = half*(one - tanh((y - h_in)/delta_in))
end function inflow_shape

subroutine ft_parameter(arg)

  use kinds
  use cla !http://web.cecs.pdx.edu/~zaron/pub/CLA-F90.html
  USE param
  USE variables
  USE flow_type
  USE complex_geometry
  USE decomp_2d

  implicit none

  integer,intent(in) :: arg
  integer :: i,j,is
  real(mytype) :: x,y
  character(len=100) :: buffer, label
  integer :: pos, ios, line
  logical :: flag

  if (arg.eq.0) then
    iscalar = 1
    call cla_init
    call cla_register('-i','--input','Input parameter file', cla_char, 'BC-Canal.prm')
    call cla_register('-o','--output','Output diretory', cla_char, './data/')
    call cla_register('-0','--inicialization','Set ilast to zero ', cla_flag,'f')
    call cla_register('-w','--2decomp-prow','2D pencil decomposition by 2DECOMP&FFT', cla_int, '0')
    call cla_register('-l','--2decomp-pcol','2D pencil decomposition by 2DECOMP&FFT', cla_int, '0')
    call cla_validate("incompact3d")
    !
    call cla_get('-i',filepath)
    call cla_get('-o',datapath)
    call cla_get('-w',p_row)
    call cla_get('-l',p_col)
  endif

  if (arg.eq.1) then !Defining default values
    declramp=zero
    x0ramp=zero
    layer=zero
    sponge_type = 0
    sponge_type2 = 0
    allocate(phi_type(nphi))
    phi_type = 1
    initstats1 = 10000000
    sponge_init = 100000000
    sponge_nt = 1
    sponge_xloc = three
    sponge_xref = three*ten*ten
    xlx_pi = zero
    xlx_pf = zero
    !Canal
    inflow_type = 1
    h_in = one
    noise_in = 0.05_mytype
    delta_in = 0.05_mytype
    istat0 = 100000000
    df_lx = 0.5_mytype
    df_ly = 0.1_mytype
    df_lz = 0.2_mytype
    iplanes = 100000000
    !velocity
    nclx1 = 2 ; nclxn = 2
    ncly1 = 2 ; nclyn = 1
    nclz1 = 0 ; nclzn = 0
    !scalar
    nclxS1 = 2 ; nclxSn = 2
    nclyS1 = 1 ; nclySn = 1
    nclzS1 = 0 ; nclzSn = 0
  endif

  open(10,file=filepath,status='old',form='formatted')
  ios=0; line=0
  do while (ios == 0)
    read(10, '(A)', iostat=ios) buffer
    if (ios == 0) then
      line = line + 1
      pos = scan(buffer, '    ')
      label = buffer(1:pos)
      buffer = buffer(pos+1:)
      select case (label)
      case ('initstats1')
         if (arg.eq.1) read(buffer, *, iostat=ios) initstats1
      case ('phi_type')
         if (arg.eq.1) read(buffer, *, iostat=ios) phi_type
      case ('sponge_init')
         if (arg.eq.1) read(buffer, *, iostat=ios) sponge_init
      case ('sponge_nt')
         if (arg.eq.1) read(buffer, *, iostat=ios) sponge_nt
      case ('sponge_type')
         if (arg.eq.1) read(buffer, *, iostat=ios) sponge_type
      case ('sponge_type2')
         if (arg.eq.1) read(buffer, *, iostat=ios) sponge_type2
      case ('sponge_xloc')
         if (arg.eq.1) read(buffer, *, iostat=ios) sponge_xloc
      case ('sponge_xref')
         if (arg.eq.1) read(buffer, *, iostat=ios) sponge_xref
      case ('xlx_pf')
         if (arg.eq.1) read(buffer, *, iostat=ios) xlx_pf
      case ('xlx_pi')
         if (arg.eq.1) read(buffer, *, iostat=ios) xlx_pi
      case ('inflow_type')
         if (arg.eq.1) read(buffer, *, iostat=ios) inflow_type
      case ('h_in')
         if (arg.eq.1) read(buffer, *, iostat=ios) h_in
      case ('noise_in')
         if (arg.eq.1) read(buffer, *, iostat=ios) noise_in
      case ('delta_in')
         if (arg.eq.1) read(buffer, *, iostat=ios) delta_in
      case ('istat0')
         if (arg.eq.1) read(buffer, *, iostat=ios) istat0
      case ('iplanes')
         if (arg.eq.1) read(buffer, *, iostat=ios) iplanes
      case ('df_lx')
         if (arg.eq.1) read(buffer, *, iostat=ios) df_lx
      case ('df_ly')
         if (arg.eq.1) read(buffer, *, iostat=ios) df_ly
      case ('df_lz')
         if (arg.eq.1) read(buffer, *, iostat=ios) df_lz
#include "parameters_input.f90"
      end select
    endif
  enddo
  close(10)

  if (arg.eq.1) then

    y0ramp = zero

    call cla_get('-0',flag)
    if (flag) ilast = 0

    if (nclx1.eq.0.and.nclxn.eq.0) then
      nclx=.true.
      nxm=nx
    else
      nclx=.false.
      nxm=nx-1
    endif
    if (ncly1.eq.0.and.nclyn.eq.0) then
      ncly=.true.
      nym=ny
    else
      ncly=.false.
      nym=ny-1
    endif
    if (nclz1.eq.0.and.nclzn.eq.0) then
      nclz=.true.
      nzm=nz
    else
      nclz=.false.
      nzm=nz-1
    endif

    dx=xlx/real(nxm,mytype)
    dy=yly/real(nym,mytype)
    dz=zlz/real(nzm,mytype)

    !Areas for flow-rate integration (trapezoidal rule)
    allocate(area_yz1(xsize(2),xsize(3)), area_yzn(xsize(2),xsize(3)))
    area_yzn=dy*dz
    if (.not.ncly) then
      if (xstart(2) .eq. 1 ) area_yzn(1       ,:)=area_yzn(1       ,:)*half
      if (xend(2)   .eq. ny) area_yzn(xsize(2),:)=area_yzn(xsize(2),:)*half
    endif
    if (.not.nclz) then
      if (xstart(3) .eq. 1 ) area_yzn(:,1       )=area_yzn(:,1       )*half
      if (xend(3)   .eq. nz) area_yzn(:,xsize(3))=area_yzn(:,xsize(3))*half
    endif
    !Inlet: only the duct 0 <= y < h_in
    area_yz1 = area_yzn
    do j = xstart(2), xend(2)
      y = real(j-1,mytype)*dy
      if (y .ge. h_in - 1.0e-6_mytype) area_yz1(j-xstart(2)+1,:) = zero
    enddo

    if (nclx) then
      nx_pi = nx            !precursor: whole domain is the duct
    elseif (inflow_type .eq. 1) then
      nx_pi = int(xlx_pi / dx)+1
    else
      nx_pi = 1
    endif
    nx_pf = int(xlx_pf / dx)+1
    nx_xref = int(sponge_xref / dx)+1
    if (nx_xref .gt. nx) nx_xref = nx

    allocate(sponge_ux(xsize(2)))
    sponge_ux = zero
    allocate(sponge_phi(xsize(2),nphi))
    sponge_phi = zero

    allocate(ramp(nx))
    ramp = zero

    allocate(abs_coef_x(1:xsize(1)))
    allocate(abs_coef2_x(1:xsize(1)))
    do i=1,xsize(1)
      x=real( i - 1 ,mytype)*dx
      abs_coef_x(i)  = half * (one + tanh(x - xlx + sponge_xloc))
      abs_coef2_x(i) = half * (one + tanh(x - xlx + sponge_xloc - two))
    enddo

    call decomp_info_init(sponge_nt, ny, nz, sponge_tyzplane)
    if ( sponge_type .eq. 1 ) then
      call alloc_x(sponge_ux1, sponge_tyzplane)
      sponge_ux1 = zero
    endif
    if ( sponge_type2 .eq. 1 ) then
      allocate(sponge_phi1(sponge_tyzplane%xsz(1),sponge_tyzplane%xsz(2),sponge_tyzplane%xsz(3),nphi))
      sponge_phi1 = zero
    endif

    allocate(phi_clip(nphi))
    phi_clip(:) = cp(:)

    !Statistics
    nacc = 0
    allocate(s_u (xsize(1),xsize(2),xsize(3)), s_v (xsize(1),xsize(2),xsize(3)), &
             s_w (xsize(1),xsize(2),xsize(3)), s_c (xsize(1),xsize(2),xsize(3)), &
             s_uu(xsize(1),xsize(2),xsize(3)), s_vv(xsize(1),xsize(2),xsize(3)), &
             s_ww(xsize(1),xsize(2),xsize(3)), s_uv(xsize(1),xsize(2),xsize(3)), &
             s_cc(xsize(1),xsize(2),xsize(3)), s_vc(xsize(1),xsize(2),xsize(3)), &
             s_uc(xsize(1),xsize(2),xsize(3)))
    s_u=zero; s_v=zero; s_w=zero; s_c=zero; s_uu=zero; s_vv=zero
    s_ww=zero; s_uv=zero; s_cc=zero; s_vc=zero; s_uc=zero

    if (nrank==0) then
      print *,'========================Canal=============================='
      if (nclx) then
        print *,'Mode               : periodic precursor duct'
      elseif (inflow_type.eq.0) then
        print *,'Mode               : prescribed inflow profile + noise'
      elseif (inflow_type.eq.2) then
        print *,'Mode               : synthetic inflow (digital filter)'
        write(*,"(' df_lx, ly, lz      : ',3F10.4)") df_lx, df_ly, df_lz
      else
        print *,'Mode               : recycling channel (pre-circulation)'
      endif
      write(*,"(' h_in, noise_in     : ',2F10.4)") h_in, noise_in
      write(*,"(' xlx_pi, xlx_pf     : ',2F10.4)") xlx_pi, xlx_pf
      write(*,"(' nx_pi, nx_pf, xref : ',3I8)") nx_pi, nx_pf, nx_xref
      write(*,"(' istat0             : ',I12)") istat0
      write(*,*) 'Input File         : ', trim(filepath)
      write(*,*) 'Output diretory    : ', trim(datapath)
      print *,'==========================================================='
    endif
  endif
  return
end subroutine ft_parameter
!********************************************************************
subroutine geomcomplex(epsi,nxi,nxf,ny,nyi,nyf,nzi,nzf,dx,yp,dz,remp)
  ! No immersed body in this configuration
  use decomp_2d, only : mytype
  implicit none
  real(mytype),dimension(nxi:nxf,nyi:nyf,nzi:nzf) :: epsi
  real(mytype),dimension(ny) :: yp
  integer                    :: nxi,nxf,ny,nyi,nyf,nzi,nzf
  real(mytype)               :: dx,dz
  real(mytype)               :: remp
  return
end subroutine geomcomplex
!********************************************************************
subroutine force_flow_rate(ux, i1, i2)
  ! Rescale ux in planes i1..i2 so that the mean flow rate through the
  ! duct is h_in per unit width (U_bulk = 1)
  USE param
  USE variables
  USE decomp_2d
  USE flow_type
  implicit none
  real(mytype),dimension(xsize(1),xsize(2),xsize(3)) :: ux
  integer, intent(in) :: i1, i2
  real(mytype) :: q, qsum
  integer :: i
  qsum = zero
  do i=i1,i2
    call flow_rate(ux(i,:,:), q, area_yz1)
    qsum = qsum + q
  enddo
  qsum = real(i2-i1+1,mytype) * h_in * zlz / qsum
  do i=i1,i2
    ux(i,:,:) = ux(i,:,:) * qsum
  enddo
end subroutine force_flow_rate
!********************************************************************
subroutine rest_zone(ux, uy, uz, i1, i2)
  ! Hold the fluid above the recycling duct at rest (acts as its lid)
  USE param
  USE variables
  USE decomp_2d
  USE flow_type
  implicit none
  real(mytype),dimension(xsize(1),xsize(2),xsize(3)) :: ux, uy, uz
  integer, intent(in) :: i1, i2
  integer :: j
  real(mytype) :: y
  do j=1,xsize(2)
    y = real(j+xstart(2)-2,mytype)*dy
    if (y .ge. h_in - 1.0e-6_mytype) then
      ux(i1:i2,j,:) = zero
      uy(i1:i2,j,:) = zero
      uz(i1:i2,j,:) = zero
    endif
  enddo
end subroutine rest_zone
!********************************************************************
subroutine accumulate_stats(ux,uy,uz,phi1)
  USE param
  USE variables
  USE decomp_2d
  USE decomp_2d_io
  USE flow_type
  implicit none
  real(mytype),dimension(xsize(1),xsize(2),xsize(3)) :: ux,uy,uz
  real(mytype),dimension(xsize(1),xsize(2),xsize(3),nphi) :: phi1
  real(mytype) :: rn
  character(len=120) :: fn

  if (itime .ge. istat0) then
    nacc = nacc + 1
    s_u  = s_u  + ux
    s_v  = s_v  + uy
    s_w  = s_w  + uz
    s_c  = s_c  + phi1(:,:,:,1)
    s_uu = s_uu + ux*ux
    s_vv = s_vv + uy*uy
    s_ww = s_ww + uz*uz
    s_uv = s_uv + ux*uy
    s_cc = s_cc + phi1(:,:,:,1)*phi1(:,:,:,1)
    s_vc = s_vc + uy*phi1(:,:,:,1)
    s_uc = s_uc + ux*phi1(:,:,:,1)
  endif

  if (nacc .gt. 0 .and. (mod(itime,isave).eq.0 .or. itime.eq.ilast)) then
    rn = one/real(nacc,mytype)
    fn = trim(datapath)//'/stats/u';  call decomp_2d_write_one(1,s_u *rn,fn)
    fn = trim(datapath)//'/stats/v';  call decomp_2d_write_one(1,s_v *rn,fn)
    fn = trim(datapath)//'/stats/w';  call decomp_2d_write_one(1,s_w *rn,fn)
    fn = trim(datapath)//'/stats/c';  call decomp_2d_write_one(1,s_c *rn,fn)
    fn = trim(datapath)//'/stats/uu'; call decomp_2d_write_one(1,s_uu*rn,fn)
    fn = trim(datapath)//'/stats/vv'; call decomp_2d_write_one(1,s_vv*rn,fn)
    fn = trim(datapath)//'/stats/ww'; call decomp_2d_write_one(1,s_ww*rn,fn)
    fn = trim(datapath)//'/stats/uv'; call decomp_2d_write_one(1,s_uv*rn,fn)
    fn = trim(datapath)//'/stats/cc'; call decomp_2d_write_one(1,s_cc*rn,fn)
    fn = trim(datapath)//'/stats/vc'; call decomp_2d_write_one(1,s_vc*rn,fn)
    fn = trim(datapath)//'/stats/uc'; call decomp_2d_write_one(1,s_uc*rn,fn)
    if (nrank.eq.0) then
      open(77,file=trim(datapath)//'/stats/nacc.txt',status='replace')
      write(77,*) nacc, istat0, itime
      close(77)
    endif
  endif
end subroutine accumulate_stats
!********************************************************************
subroutine write_planes(ux,uy,phi1)
  ! Spanwise-averaged xy planes of ux, uy and phi every iplanes steps
  USE param
  USE variables
  USE decomp_2d
  USE decomp_2d_io
  USE flow_type
  implicit none
  real(mytype),dimension(xsize(1),xsize(2),xsize(3)) :: ux,uy
  real(mytype),dimension(xsize(1),xsize(2),xsize(3),nphi) :: phi1
  real(mytype),dimension(ysize(1),ysize(2),ysize(3)) :: temp2
  real(mytype),dimension(zsize(1),zsize(2),zsize(3)) :: temp3
  character(len=120) :: fn

  call transpose_x_to_y (ux,temp2)
  call transpose_y_to_z (temp2,temp3)
  call mean_plane_z(temp3,zsize(1),zsize(2),zsize(3),temp3(:,:,1))
  write(fn,"('/planes/uxm',I6.6)") itime/iplanes
  call decomp_2d_write_plane(3,temp3,3,1,trim(datapath)//trim(fn))

  call transpose_x_to_y (uy,temp2)
  call transpose_y_to_z (temp2,temp3)
  call mean_plane_z(temp3,zsize(1),zsize(2),zsize(3),temp3(:,:,1))
  write(fn,"('/planes/uym',I6.6)") itime/iplanes
  call decomp_2d_write_plane(3,temp3,3,1,trim(datapath)//trim(fn))

  call transpose_x_to_y (phi1(:,:,:,1),temp2)
  call transpose_y_to_z (temp2,temp3)
  call mean_plane_z(temp3,zsize(1),zsize(2),zsize(3),temp3(:,:,1))
  write(fn,"('/planes/phim',I6.6)") itime/iplanes
  call decomp_2d_write_plane(3,temp3,3,1,trim(datapath)//trim(fn))
end subroutine write_planes
!********************************************************************
subroutine boundary_conditions (ux,uy,uz,phi1,ep1)

  USE param
  USE variables
  USE decomp_2d
  USE flow_type
  USE MPI

  implicit none

  real(mytype),dimension(xsize(1),xsize(2),xsize(3)) :: ux,uy,uz,ep1
  real(mytype),dimension(xsize(1),xsize(2),xsize(3),nphi) :: phi1
  !
  real(mytype),dimension(xsize(2),xsize(3)) :: avg_tmp, r1, r2, r3
  real(mytype),dimension(ny) :: sponge_tmp,sponge_tmp1
  !
  real(mytype) :: cx, ct2, y, udx, trap, cmax, cmax1
  real(mytype), external :: inflow_shape
  integer :: i,ii,j,k,is,code

  if (itr .eq. 1) call accumulate_stats(ux,uy,uz,phi1)
  if (itr .eq. 1 .and. mod(itime,iplanes).eq.0) call write_planes(ux,uy,phi1)

  !=================== precursor (periodic in x) ======================
  if (nclx) then
    call force_flow_rate(ux, 1, xsize(1))
    return
  endif

  !time coefficient for the outlet sponge zone
  ct2=half+half*tanh(t-real(sponge_init, mytype)*dt)

  !=========================== inflow =================================
  if (inflow_type .eq. 1) then
    !Pre-circulation channel: constant flow rate + recycling
    call force_flow_rate(ux, 1, nx_pi)
    ii = nx_pi*2/3-1
    do i=1,5
      ux(i,:,:) = ux(ii+i,:,:)
      uy(i,:,:) = uy(ii+i,:,:)
      uz(i,:,:) = uz(ii+i,:,:)
    enddo
    call rest_zone(ux, uy, uz, 1, nx_pi)
    bxx1(:,:)=ux(1,:,:)
    bxy1(:,:)=uy(1,:,:)
    bxz1(:,:)=uz(1,:,:)
  elseif (inflow_type .eq. 2) then
    call digital_filter_inflow()
    call flow_rate(bxx1, trap, area_yzn)
    bxx1 = bxx1 * h_in * zlz / trap
  else
    !Prescribed profile + white noise
    call random_number(r1)
    call random_number(r2)
    call random_number(r3)
    do k=1,xsize(3)
      do j=1,xsize(2)
        y=real(j+xstart(2)-2,mytype)*dy
        trap = inflow_shape(y) * tanh(sqrt(pi)/zpone*y)
        bxx1(j,k) = trap * (one + noise_in*(two*r1(j,k)-one))
        bxy1(j,k) = trap * noise_in*(two*r2(j,k)-one)
        bxz1(j,k) = trap * noise_in*(two*r3(j,k)-one)
      enddo
    enddo
    call flow_rate(bxx1, trap, area_yzn)
    bxx1 = bxx1 * h_in * zlz / trap
  endif

  !=========================== outflow ================================
  udx = one / dx
  if (u1==2) then
    cx=u2*gdt(itr)*udx
  else
    stop 'not prepared for u1 /= 2'
  endif

  !Start the sponge zone once the current reaches the outlet
  if (sponge_init .ge. 100000000) then
    cmax = maxval(phi1(nx,:,:,1))
    call MPI_ALLREDUCE(cmax,cmax1,1,real_type,MPI_MAX,MPI_COMM_WORLD,code)
    if (cmax1 .gt. 0.01_mytype) then
      sponge_init = itime + 2*sponge_nt
      if (nrank.eq.0) write(*,*) 'Front at outlet, itime, t =', itime, t, &
                                 ' sponge_init =', sponge_init
      if (nrank.eq.0) then
        open(77,file=trim(datapath)//'/front_at_outlet.txt',status='replace')
        write(77,*) itime, t, sponge_init
        close(77)
      endif
    endif
  endif

  if ( sponge_type .eq. 1) then !intrinsic value
    i = mod(itime,sponge_nt)+1
    sponge_ux1(i,:,:) = ux(nx_xref,:,:)
    if (ct2 .gt. zero) then
      call mean_plane_x(sponge_ux1, sponge_nt, xsize(2), xsize(3), avg_tmp)
      sponge_tmp = zero
      sponge_tmp1 = zero
      do j=xstart(2),xend(2)
        do k=1,xsize(3)
          sponge_tmp(j) = sponge_tmp(j) + avg_tmp(j-xstart(2)+1,k)
        enddo
      enddo
      call MPI_ALLREDUCE(sponge_tmp,sponge_tmp1,ny,real_type,MPI_SUM,MPI_COMM_WORLD,code)
      sponge_tmp1 = sponge_tmp1/real(nz, mytype)
      trap = half*(sponge_tmp1(1)+sponge_tmp1(ny))*dy
      do j=2,ny-1
        trap = trap + sponge_tmp1(j)*dy
      enddo
      do j=1,xsize(2)
        sponge_ux(j) = sponge_tmp1(j+xstart(2)-1)
      enddo
      sponge_ux = sponge_ux * h_in / trap !flow rate per width unit at outlet
      do k=1,xsize(3)
        do j=1,xsize(2)
          do i=nx_pf,xsize(1)
            ux(i,j,k) = ux(i,j,k)+(sponge_ux(j)-ux(i,j,k))*ct2*abs_coef_x(i)
          enddo
        enddo
      enddo
    endif
  endif

  !Convective outflow
  do k=1,xsize(3)
    do j=1,xsize(2)
      bxxn(j,k)=ux(nx,j,k)-cx*(ux(nx,j,k)-ux(nx-1,j,k))
      bxyn(j,k)=uy(nx,j,k)-cx*(uy(nx,j,k)-uy(nx-1,j,k))
      bxzn(j,k)=uz(nx,j,k)-cx*(uz(nx,j,k)-uz(nx-1,j,k))
    enddo
  enddo

  !=========================== scalar =================================
  do is=1, nphi
    avg_tmp = zero
    if ( phi_type(is) == 1 ) then !dense fluid / particle-laden
      do j=1,xsize(2)
        y=real(j+xstart(2)-2,mytype)*dy
        avg_tmp(j,:) = cp(is)*inflow_shape(y)
      enddo
    elseif ( phi_type(is) == 3 ) then !numerical dye
      avg_tmp = cp(is)
    endif
    do i=1, nx_pi
      phi1(i,:,:,is) = avg_tmp
    enddo
    !Sponge zone (Schuch et al. 2018 style): absorb the dense fluid
    if (sponge_type2 .eq. 3) then
      do k=1,xsize(3)
        do j=1,xsize(2)
          do i=nx_pf,xsize(1)
            phi1(i,j,k,is) = phi1(i,j,k,is)*(one-ct2*abs_coef2_x(i))
          enddo
        enddo
      enddo
    endif
  enddo
  !Outflow
  do k=1,xsize(3)
    do j=1,xsize(2)
      phi1(nx,j,k,:)=phi1(nx,j,k,:)-cx*(phi1(nx,j,k,:)-phi1(nx-1,j,k,:))
    enddo
  enddo

  return
end subroutine boundary_conditions
!********************************************************************
!********************************************************************
! Gaussian random numbers from a xorshift64 + Box-Muller generator.
! Every rank draws the same sequence (same seed, same call count), so
! the full inlet plane is generated redundantly and no MPI is needed.
!********************************************************************
subroutine df_gauss(n, g)
  use decomp_2d, only : mytype
  use flow_type, only : df_seed
  implicit none
  integer, intent(in) :: n
  real(mytype), intent(out) :: g(n)
  integer :: i
  real(8) :: u1, u2
  do i = 1, n, 2
    u1 = df_uniform()
    u2 = df_uniform()
    g(i) = real(sqrt(-2.0d0*log(u1))*cos(6.283185307179586d0*u2), mytype)
    if (i+1 .le. n) g(i+1) = real(sqrt(-2.0d0*log(u1))*sin(6.283185307179586d0*u2), mytype)
  enddo
contains
  real(8) function df_uniform()
    df_seed = ieor(df_seed, ishft(df_seed, 13))
    df_seed = ieor(df_seed, ishft(df_seed, -7))
    df_seed = ieor(df_seed, ishft(df_seed, 17))
    ! 53 high bits -> (0, 1]
    df_uniform = (real(ishft(df_seed, -11), 8) + 1.0d0) * 2.0d0**(-53)
  end function df_uniform
end subroutine df_gauss

!********************************************************************
! Digital-filter synthetic inflow: fills bxx1, bxy1, bxz1.
!********************************************************************
subroutine digital_filter_inflow()
  USE param
  USE variables
  USE decomp_2d
  USE flow_type
  implicit none
  real(mytype), allocatable, save :: rnd(:,:,:), tmp(:,:,:)
  real(mytype) :: c1, c2, a, yv, s
  real(mytype) :: row(6)
  integer :: j, k, jj, kk, kw, m, jg, kg, ios

  if (.not. df_ready) then
    df_ny = nint(h_in/dy) + 1
    allocate(df_prof(df_ny, 5))
    open(21, file='inflow_stats.txt', status='old', action='read')
    do j = 1, df_ny
      read(21, *) row        ! y U uu vv ww uv
      df_prof(j,1) = row(2)
      a = sqrt(max(row(3), zero))
      df_prof(j,2) = a
      if (a .gt. 1.0e-10_mytype) then
        df_prof(j,3) = row(6) / a
      else
        df_prof(j,3) = zero
      endif
      df_prof(j,4) = sqrt(max(row(4) - df_prof(j,3)**2, zero))
      df_prof(j,5) = sqrt(max(row(5), zero))
    enddo
    close(21)
    df_nfy = max(1, nint(df_ly/dy))
    df_nfz = max(1, nint(df_lz/dz))
    allocate(df_by(-2*df_nfy:2*df_nfy), df_bz(-2*df_nfz:2*df_nfz))
    do m = -2*df_nfy, 2*df_nfy
      df_by(m) = exp(-pi*real(m,mytype)**2/(two*real(df_nfy,mytype)**2))
    enddo
    df_by = df_by / sqrt(sum(df_by**2))
    do m = -2*df_nfz, 2*df_nfz
      df_bz(m) = exp(-pi*real(m,mytype)**2/(two*real(df_nfz,mytype)**2))
    enddo
    df_bz = df_bz / sqrt(sum(df_bz**2))
    allocate(df_psi(3, df_ny, nz))
    allocate(rnd(3, 1-2*df_nfy:df_ny+2*df_nfy, nz))
    allocate(tmp(3, df_ny, nz))
    df_psi = zero
    df_ready = .true.
    if (nrank.eq.0) write(*,*) 'Digital filter: ny_in, nfy, nfz =', df_ny, df_nfy, df_nfz
  endif

  !new spatially filtered random field (filter in y, then periodic in z)
  call df_gauss(size(rnd), rnd)
  tmp = zero
  do k = 1, nz
    do j = 1, df_ny
      do m = -2*df_nfy, 2*df_nfy
        tmp(:,j,k) = tmp(:,j,k) + df_by(m) * rnd(:,j+m,k)
      enddo
    enddo
  enddo
  rnd(:,1:df_ny,:) = zero
  do k = 1, nz
    do m = -2*df_nfz, 2*df_nfz
      kk = modulo(k-1+m, nz) + 1
      rnd(:,1:df_ny,k) = rnd(:,1:df_ny,k) + df_bz(m) * tmp(:,1:df_ny,kk)
    enddo
  enddo
  !time correlation, Lagrangian time scale T = df_lx / U_b (U_b = 1)
  if (itime .le. ifirst) then
    df_psi = rnd(:,1:df_ny,:)
  else
    c1 = exp(-pi*dt/(two*df_lx))
    c2 = sqrt(one - exp(-pi*dt/df_lx))
    df_psi = df_psi*c1 + rnd(:,1:df_ny,:)*c2
  endif

  !Lund scaling onto the local part of the inlet plane
  bxx1 = zero; bxy1 = zero; bxz1 = zero
  do k = 1, xsize(3)
    kg = k + xstart(3) - 1
    do j = 1, xsize(2)
      jg = j + xstart(2) - 1
      if (jg .le. df_ny) then
        bxx1(j,k) = df_prof(jg,1) + df_prof(jg,2)*df_psi(1,jg,kg)
        bxy1(j,k) = df_prof(jg,3)*df_psi(1,jg,kg) + df_prof(jg,4)*df_psi(2,jg,kg)
        bxz1(j,k) = df_prof(jg,5)*df_psi(3,jg,kg)
      endif
    enddo
  enddo
end subroutine digital_filter_inflow

subroutine flow_rate(plane1, q1, area)

  USE decomp_2d
  USE MPI
  USE param, only: zero

  implicit none

  real(mytype), intent(in), dimension(xsize(2),xsize(3)) :: plane1, area
  real(mytype), intent(out) :: q1
  real(mytype) :: q
  integer :: j,k, code

  q = zero; q1 = zero
  do k=1,xsize(3)
    do j=1,xsize(2)
      q=q+plane1(j,k)*area(j,k)
    enddo
  enddo

  call MPI_ALLREDUCE(q,q1,1,real_type,MPI_SUM,MPI_COMM_WORLD,code)

end subroutine flow_rate
!********************************************************************
subroutine init (ux1,uy1,uz1,ep1,phi1,gx1,gy1,gz1,phis1,hx1,hy1,hz1,phiss1)

  USE decomp_2d
  USE decomp_2d_io
  USE variables
  USE param
  USE MPI
  USE flow_type

  implicit none

  real(mytype),dimension(xsize(1),xsize(2),xsize(3)) :: ux1,uy1,uz1,ep1
  real(mytype),dimension(xsize(1),xsize(2),xsize(3)) :: gx1,gy1,gz1
  real(mytype),dimension(xsize(1),xsize(2),xsize(3)) :: hx1,hy1,hz1
  real(mytype),dimension(xsize(1),xsize(2),xsize(3),nphi) :: phi1,phis1,phiss1

  real(mytype) :: y, trap
  real(mytype), external :: inflow_shape
  integer :: k,j,i,ii,ijk,code,is
  character(120) :: filename

  phi1 = zero
  ux1=zero; uy1=zero; uz1=zero

  if (iin.eq.1 .and. nx_pi .gt. 1) then
    !pre-circulation channel: profile + white noise
    call system_clock(count=code)
    call random_seed(size = ii)
    call random_seed(put = code+63946*nrank*(/ (i - 1, i = 1, ii) /))
    call random_number(ux1)
    call random_number(uy1)
    call random_number(uz1)
    ux1 = (two*ux1-one)*noise1
    uy1 = (two*uy1-one)*noise1
    uz1 = (two*uz1-one)*noise1
    do i=nx_pi+1,xsize(1)
      ux1(i,:,:) = zero; uy1(i,:,:) = zero; uz1(i,:,:) = zero
    enddo
    do j=1,xsize(2)
      y=real(j+xstart(2)-2,mytype)*dy
      bxx1(j,:) = tanh(sqrt(pi)/zpone*y)
    enddo
    call flow_rate(bxx1, trap, area_yz1)
    bxx1 = bxx1 * h_in * zlz / trap
    do i=1,nx_pi
      ux1(i,:,:) = ux1(i,:,:) + bxx1(:,:)
    enddo
    call rest_zone(ux1, uy1, uz1, 1, nx_pi)
    if (nrank==0) write(*,*) "Init: duct with profile + white noise"
  elseif (iin.eq.2) then
    if (nrank==0) write(*,*) "Init: reading velocity from ", trim(datapath)//'/init/'
    filename = trim(datapath)//'/init/ux'
    call decomp_2d_read_one(1,ux1,filename)
    filename = trim(datapath)//'/init/uy'
    call decomp_2d_read_one(1,uy1,filename)
    filename = trim(datapath)//'/init/uz'
    call decomp_2d_read_one(1,uz1,filename)
  else
    !inflow_type = 0 : start from rest with the random seed initialised
    call system_clock(count=code)
    call random_seed(size = ii)
    call random_seed(put = code+63946*nrank*(/ (i - 1, i = 1, ii) /))
    if (nrank==0) write(*,*) "Init: domain at rest"
  endif

  do is=1,nphi
    do ijk=1,xsize(1)*xsize(2)*xsize(3)
      phis1(ijk,1,1,is)=phi1(ijk,1,1,is)
      phiss1(ijk,1,1,is)=phis1(ijk,1,1,is)
    enddo
  enddo

  gx1=ux1; gy1=uy1; gz1=uz1
  hx1=gx1; hy1=gy1; hz1=gz1

  return
end subroutine init
!*******************************************************************
subroutine pre_correc(ux,uy,uz)

  USE decomp_2d
  USE variables
  USE param
  USE MPI
  USE flow_type, only: area_yz1, area_yzn

  implicit none

  real(mytype),dimension(xsize(1),xsize(2),xsize(3)) :: ux,uy,uz
  integer :: i,j,k

  real(mytype) :: qx1,qxn,qmiss

  !********NCLX==2*************************************
  if (nclx1==2.and.nclxn==2) then
    call flow_rate(bxx1, qx1, area_yzn)
    call flow_rate(bxxn, qxn, area_yzn)
    qmiss = (qx1 - qxn)/(yly*zlz)
    bxxn(:,:) = bxxn(:,:) + qmiss
    if (nrank==0 .and. mod(itime,itest)==0) print *,'Q/Lz   x1, xn, miss',&
         real(qx1/zlz,4), real(qxn/zlz,4), real(qmiss,4)
  endif

  if (nclx1==2) then
    do k=1,xsize(3)
      do j=1,xsize(2)
        dpdyx1(j,k)=dpdyx1(j,k)*gdt(itr)
        dpdzx1(j,k)=dpdzx1(j,k)*gdt(itr)
      enddo
    enddo
    do k=1,xsize(3)
      do j=1,xsize(2)
        ux(1 ,j,k)=bxx1(j,k)
        uy(1 ,j,k)=bxy1(j,k)+dpdyx1(j,k)
        uz(1 ,j,k)=bxz1(j,k)+dpdzx1(j,k)
      enddo
    enddo
  endif
  if (nclxn==2) then
    do k=1,xsize(3)
      do j=1,xsize(2)
        dpdyxn(j,k)=dpdyxn(j,k)*gdt(itr)
        dpdzxn(j,k)=dpdzxn(j,k)*gdt(itr)
      enddo
    enddo
    do k=1,xsize(3)
      do j=1,xsize(2)
        ux(nx,j,k)=bxxn(j,k)
        uy(nx,j,k)=bxyn(j,k)+dpdyxn(j,k)
        uz(nx,j,k)=bxzn(j,k)+dpdzxn(j,k)
      enddo
    enddo
  endif

  !********NCLY==2*************************************
  if (ncly1==2) then
    if (xstart(2)==1) then
      do k=1,xsize(3)
        do i=1,xsize(1)
          dpdxy1(i,k)=dpdxy1(i,k)*gdt(itr)
          dpdzy1(i,k)=dpdzy1(i,k)*gdt(itr)
        enddo
      enddo
      do k=1,xsize(3)
        do i=1,xsize(1)
          ux(i,1,k)=byx1(i,k)+dpdxy1(i,k)
          uy(i,1,k)=byy1(i,k)
          uz(i,1,k)=byz1(i,k)+dpdzy1(i,k)
        enddo
      enddo
    endif
  endif

  if (nclyn==2) then
    if (xend(2)==ny) then
      do k=1,xsize(3)
        do i=1,xsize(1)
          dpdxyn(i,k)=dpdxyn(i,k)*gdt(itr)
          dpdzyn(i,k)=dpdzyn(i,k)*gdt(itr)
        enddo
      enddo
      do k=1,xsize(3)
        do i=1,xsize(1)
          ux(i,xsize(2),k)=byxn(i,k)+dpdxyn(i,k)
          uy(i,xsize(2),k)=byyn(i,k)
          uz(i,xsize(2),k)=byzn(i,k)+dpdzyn(i,k)
        enddo
      enddo
    endif
  endif

  !********NCLY==1*************************************
  if (ncly1==1) then
    if (xstart(2)==1) then
      do k=1,xsize(3)
        do i=1,xsize(1)
          uy(i,1,k)=zero
        enddo
      enddo
    endif
  endif

  if (nclyn==1) then
    if (xend(2)==ny) then
      do k=1,xsize(3)
        do i=1,xsize(1)
          uy(i,xsize(2),k)=zero
        enddo
      enddo
    endif
  endif

  return
end subroutine pre_correc

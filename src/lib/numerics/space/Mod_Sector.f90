!> Rotational periodicity about the x axis: the turn of a state, and the periodic sectors of a 3-D mesh.
!> A 3-D block whose two k faces carry 200 is a sector of the full revolution, periodic in itself: its
!> node plane k = nk is the plane k = 0 turned about the x axis by the sector's angle, node for node,
!> and the flow beyond each end is the block's other end, turned. setup_sectors makes each 200 record
!> of such a block a connection (201) to the cell at the other end, which the ghosts copy turned by
!> the record's angle (Lib_Ghost) and whose flux is computed once, by its owner record, and handed
!> to the partner turned back (Mod_BC_Fluxes): what leaves one end enters the other, exactly, with
!> its momentum turned. Across k, in the block and over the seam, the states are reconstructed in
!> the cylindrical components of each cell (its velocity and AG tensor turned by minus its azimuth)
!> and the two states of the face turned by the face's azimuth (Mod_Fluxes, Mod_BC_Fluxes): a flow
!> that does not vary about the axis has the same components in every cell, no slope across k, and
!> the same state on the two sides of every k face.
module ICE_Mod_Sector
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use ICE_Lib_AG, only: turn_tensor_AG

  implicit none
  private
  public :: turn_state, setup_sectors

  !> The end planes of a sector match the turn to this fraction of the azimuthal width of one of its
  !> cells at the node farthest from the axis
  real(kind=R8), parameter :: sector_fit   = 1d-2
  !> A turn of the end planes by no more than this (rad), with no turn in between, is no sector
  real(kind=R8), parameter :: sector_angle = 1d-6

contains

  !> The state q turned about the x axis by phi: the scalars kept, the velocity (slots 2:4) and the AG tensor
  !> (slots 5:10 when nb = 12) turned, (y, z) -> (c y - s z, s y + c z).
  pure subroutine turn_state(q, phi, nb)
    implicit none
    real(kind=R8),    intent(inout) :: q(:)
    real(kind=R8),    intent(in)    :: phi
    integer(kind=I4), intent(in)    :: nb
    real(kind=R8) :: c, s, v, w

    c = cos(phi) ; s = sin(phi)
    v = q(3) ; w = q(4)
    q(3) = c*v - s*w
    q(4) = s*v + c*w
    if (nb == 12) q(5:10) = turn_tensor_AG(q(5:10), c, s)

  end subroutine turn_state


  !> The periodic sectors of a 3-D mesh, at grid level level, before its connections are paired
  !> (Setup_BC). A block with 200 on a k face is a sector: both its k faces must carry 200 on every
  !> cell, and its node plane k = nk must be the plane k = 0 turned about the x axis, node for node
  !> (sector_geometry); anything else stops the setup, since 200 on the k faces of a 3-D block is no
  !> mirror. A sector of several blocks in theta is not served: its blocks have 200 on one k face. Each
  !> 200 record of a sector becomes a connection (201) to the cell at the other end of its column, its
  !> ghost the cell turned by -sang (face 5) or +sang (face 6); the block keeps the azimuths of its
  !> cells and k faces (thc, thf; the ghosts' those of their cells, turned), and the lengths of its
  !> ghost cells across k are those of the cells they copy. 200 on an i or j face mirrors, as before.
  !> An AG family on a sector stops the setup: ICE keeps the AG tensor realisable only through its
  !> diagonal in the frame of the mesh (check_prim_AG and the floors of cons_2_prim_AG), and a sector's
  !> cells lie at different azimuths, where the radial and azimuthal components are not the Cartesian
  !> ones: a cloud moving out along r alone drives P_rr below zero on its flank, held at its floor only
  !> at azimuth 0, and the run stops. MK and IG are served.
  subroutine setup_sectors(grid, level)
    use ICE_Advanced_Types_m
    use ICE_Global_m,     only: ngroups, nbase
    use ICE_Mod_Metrics,  only: meshType
    use ICE_Mod_MPI,      only: mpi_is_root
    use ICE_Parameters_m, only: pi
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: level
    integer(kind=I4), allocatable :: n200(:,:), nall(:,:)
    integer(kind=I4) :: n, b, f, ni, nj, nk, i, j, k, p, worst(2)
    real(kind=R8)    :: ang, fit
    character(len=32) :: deg

    if (meshType /= 3) return
    allocate(n200(5:6, grid%nb), nall(5:6, grid%nb))
    n200 = 0 ; nall = 0
    do n = 1, size(grid%bc)
      f = grid%bc(n)%f
      if (f < 5) cycle
      b = grid%bc(n)%b
      nall(f,b) = nall(f,b) + 1
      if (grid%bc(n)%type == 200) n200(f,b) = n200(f,b) + 1
    end do

    do b = 1, grid%nb
      grid%blk(b)%sang = 0._R8
      if (allocated(grid%blk(b)%thc)) deallocate(grid%blk(b)%thc)
      if (allocated(grid%blk(b)%thf)) deallocate(grid%blk(b)%thf)
      if (n200(5,b) + n200(6,b) == 0) cycle
      ni = grid%blk(b)%dim(1) ; nj = grid%blk(b)%dim(2) ; nk = grid%blk(b)%dim(3)
      if (any(n200(5:6,b) /= ni*nj*ngroups)) then
        write(*,'(A,I0,A,2(I0,A),2(I0,A),I0,A)') ' [ERROR] [ICE::setup_sectors] block ', b, ' of the 3-D mesh: 200 on ', &
          n200(5,b), ' of the records of its face 5 and ', n200(6,b), ' of its face 6 (', ni*nj*ngroups, &
          ' each, ', ngroups, ' families of ', ni*nj, ' cells). 200 on a k face of a 3-D block makes it a periodic '// &
          'sector, turned into itself: both its k faces must carry 200 on every cell (a sector of several blocks '// &
          'in theta is not served; 200 is no mirror on the k faces of a 3-D mesh)'
        error stop 1
      end if
      call sector_geometry(grid%blk(b)%node, ni, nj, nk, ang, fit, worst)
      if (abs(ang) <= sector_angle .or. fit > sector_fit) then
        write(*,'(A,I0,A,ES12.5,A,ES9.2,A,2(1X,I0),A,ES8.1,A)') ' [ERROR] [ICE::setup_sectors] block ', b, &
          ' carries 200 on its k faces, but its node plane k = nk is not its plane k = 0 turned about the x axis: '// &
          'the turn of ', ang, ' rad fits to ', fit, ' of the azimuthal width of a cell (node', worst, '; ', &
          sector_fit, ' needed). 200 on the k faces of a 3-D block makes it a periodic sector; it is no mirror there'
        error stop 1
      end if
      do p = 1, ngroups
        if (nbase(p) /= 12) cycle
        write(*,'(A,I0,A,I0,A)') ' [ERROR] [ICE::setup_sectors] block ', b, ' is a periodic sector (200 on its k '// &
          'faces) and family ', p, ' is AG: AG is refused on a sector. ICE keeps the AG tensor realisable only '// &
          'through its diagonal in the frame of the mesh, and the cells of a sector lie at different azimuths: '// &
          'a cloud moving out along r alone drives P_rr below zero and stops. Use MK or IG on a sector, or AG on '// &
          'a 2-D wedge (its swirl frozen)'
        error stop 1
      end do

      grid%blk(b)%sang = ang
      call sector_azimuths(grid%blk(b)%node, ni, nj, nk, ang, grid%blk(b)%thc, grid%blk(b)%thf)
      do k = 0, nk + 1, nk + 1
        do j = 1, nj ; do i = 1, ni
          grid%blk(b)%dl(i,j,k) = grid%blk(b)%dl(i,j,merge(nk, 1, k == 0))
        end do ; end do
      end do

      do n = 1, size(grid%bc)
        if (grid%bc(n)%b /= b .or. grid%bc(n)%f < 5) cycle
        f = grid%bc(n)%f
        grid%bc(n)%type = 201
        grid%bc(n)%bs = b
        grid%bc(n)%is = grid%bc(n)%i
        grid%bc(n)%js = grid%bc(n)%j
        grid%bc(n)%ks = merge(nk, 1, f == 5)
        grid%bc(n)%fs = 11 - f
        grid%bc(n)%turn = merge(-ang, ang, f == 5)
      end do

      if (mpi_is_root .and. level == 1) then
        write(deg,'(F16.6)') ang*180._R8/pi
        write(*,'(A,I0,A,I0,A)') ' [INFO] [ICE::setup_sectors] block ', b, ': a periodic sector of '// &
          trim(adjustl(deg))//' deg about x (200 on its k faces), over ', nk, ' cells: beyond each end the other '// &
          'end, turned'
      end if
    end do

  end subroutine setup_sectors


  !> The turn ang about the x axis that takes the node plane k = 0 of a block of ni x nj x nk cells to
  !> its plane k = nk, the sum of the turns between consecutive planes of the node of the plane 0
  !> farthest from the axis (2 pi for a full revolution), and how well it fits: the largest distance
  !> (largest component) of a node of the plane nk from its node of the plane 0 turned, over the
  !> azimuthal width of a cell at that farthest node, at the node worst. The nodes come in as a dummy
  !> with the block's lower bounds (ifx 2023.1, see node_planes in Mod_Metrics).
  pure subroutine sector_geometry(node, ni, nj, nk, ang, fit, worst)
    use ICE_Base_Types_m, only: ICE_vector_3D_type
    use ICE_Parameters_m, only: pi
    implicit none
    type(ICE_vector_3D_type), intent(in)  :: node(-1:,-1:,-1:)
    integer(kind=I4),         intent(in)  :: ni, nj, nk
    real(kind=R8),            intent(out) :: ang, fit
    integer(kind=I4),         intent(out) :: worst(2)
    integer(kind=I4) :: i, j, k, i0, j0
    real(kind=R8)    :: r, rmax, d, step, ca, sa, a(3), c(3), off

    rmax = -1._R8 ; i0 = 0 ; j0 = 0
    do j = 0, nj ; do i = 0, ni
      r = sqrt(node(i,j,0)%c(2)**2 + node(i,j,0)%c(3)**2)
      if (r > rmax) then
        rmax = r ; i0 = i ; j0 = j
      end if
    end do ; end do
    ang = 0._R8
    do k = 1, nk
      step = atan2(node(i0,j0,k)%c(3), node(i0,j0,k)%c(2)) - atan2(node(i0,j0,k-1)%c(3), node(i0,j0,k-1)%c(2))
      if (step >  pi) step = step - 2._R8*pi
      if (step < -pi) step = step + 2._R8*pi
      ang = ang + step
    end do
    ca = cos(ang) ; sa = sin(ang)
    off = 0._R8 ; worst = 0
    do j = 0, nj ; do i = 0, ni
      a = node(i,j,0)%c
      c = node(i,j,nk)%c
      d = max(abs(c(1) - a(1)), abs(c(2) - (a(2)*ca - a(3)*sa)), abs(c(3) - (a(2)*sa + a(3)*ca)))
      if (d > off) then
        off = d ; worst = [i, j]
      end if
    end do ; end do
    fit = huge(1._R8)
    if (rmax*abs(ang) > 0._R8) fit = off/(rmax*abs(ang)/real(nk, R8))

  end subroutine sector_geometry


  !> The azimuths about the x axis of the cells of a sector of angle ang (thc, at the mean of their eight
  !> nodes; its ghost cells across k those of the cells they copy, turned by -/+ ang) and of its k faces
  !> (thf, at the mean of their four nodes).
  subroutine sector_azimuths(node, ni, nj, nk, ang, thc, thf)
    use ICE_Base_Types_m, only: ICE_vector_3D_type
    implicit none
    type(ICE_vector_3D_type),   intent(in)  :: node(-1:,-1:,-1:)
    integer(kind=I4),           intent(in)  :: ni, nj, nk
    real(kind=R8),              intent(in)  :: ang
    real(kind=R8), allocatable, intent(out) :: thc(:,:,:), thf(:,:,:)
    integer(kind=I4) :: i, j, k
    real(kind=R8)    :: y, z

    allocate(thc(1:ni, 1:nj, -1:nk+2), thf(1:ni, 1:nj, 0:nk))
    do k = 1, nk ; do j = 1, nj ; do i = 1, ni
      y = sum(node(i-1:i, j-1:j, k-1:k)%c(2))
      z = sum(node(i-1:i, j-1:j, k-1:k)%c(3))
      thc(i,j,k) = atan2(z, y)
    end do ; end do ; end do
    thc(:,:,0)    = thc(:,:,nk)   - ang
    thc(:,:,-1)   = thc(:,:,nk-1) - ang
    thc(:,:,nk+1) = thc(:,:,1)    + ang
    thc(:,:,nk+2) = thc(:,:,2)    + ang
    do k = 0, nk ; do j = 1, nj ; do i = 1, ni
      y = sum(node(i-1:i, j-1:j, k)%c(2))
      z = sum(node(i-1:i, j-1:j, k)%c(3))
      thf(i,j,k) = atan2(z, y)
    end do ; end do ; end do

  end subroutine sector_azimuths

end module ICE_Mod_Sector

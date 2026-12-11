!> The second-order scheme of a mesh with cut-overlap boundaries (105, 106) next to its cut. The band of the cut block
!> (its cut cells, the members of its groups, and every other cell that is not retired with one of those or a retired
!> cell among its neighbours) takes the state at a face or a piece from its unit (a group, or a cell): the unit's state
!> plus a gradient, weighted least squares over the units around it (its neighbours, a group once, retired cells with
!> the values the owner fills them with, the ghost cells across one face of the block, and across an edge or a corner
!> of mirror faces the images of the block's cells), limited per variable by Barth and Jespersen at the centroids of
!> its open faces and pieces, the density kept in [0, 2 rho] there; first order when the unit or one of its points is
!> empty (rho <= rho_empty), as a side of ICE's MUSCL with an empty cell. The owner's cells that hold pieces take the
!> state at a piece from their limited index slopes (ICE's MUSCL slope of each direction, zero where one of its three
!> cells is empty) through the cell metric. Positions: the cut file's for its cells, the 24-tetrahedron centroid
!> (cell_centroid24) for every other cell; a mirror or an extrapolation (400) ghost, or the ghost of an inlet of no
!> mass flux, at the image of its cell's position across the face (an edge or corner image across each mirror face in
!> turn), a connection or periodic ghost at its source cell's position carried across the face, the ghost of any other
!> inlet on the face; any other ghost at its own centroid.
!> Set up once at second order (setup_cut_band); the gradients at each stage of a family (cut_band_stage), before any
!> face reads them; the states at a point (band_state, owner_state).
module ICE_Mod_CutBand
  use, intrinsic :: iso_fortran_env, only: I4 => int32, R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  implicit none
  private
  public :: setup_cut_band, cut_band_stage, band_state, owner_state

contains

  !> The band of every block, the positions it reads, and the owner's cells that hold pieces: at set-up, on a mesh
  !> with cut-overlap boundaries solved at second order, after Setup_Cut
  subroutine setup_cut_band(grid)
    use ICE_Global_m,         only: ngroups, ncond_max
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Mod_MPI,          only: mpi_is_root
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(I4) :: b, i, j, k, n, q, nb, ncell, nunit, npt, nsing, ntg
    type :: map3_type
      integer(I4), allocatable :: at(:,:,:)
    end type map3_type
    type(map3_type), allocatable :: hmap(:)

    nb = grid%nb
    ! the positions of the interior cells the cut file does not give
    do b = 1, nb
      do k = 1, grid%blk(b)%dim(3) ; do j = 1, grid%blk(b)%dim(2) ; do i = 1, grid%blk(b)%dim(1)
        if (ieee_is_nan(grid%blk(b)%cut_x(1, i, j, k))) grid%blk(b)%cut_x(:, i, j, k) = x24(grid, b, i, j, k)
      enddo ; enddo ; enddo
    enddo
    ! the ghost cells across one face, from family 1's records
    do n = 1, size(grid%bc), ngroups
      call ghost_position(grid, n)
    enddo
    ! the band of each block
    ncell = 0 ; nunit = 0 ; npt = 0 ; nsing = 0 ; ntg = 0
    do b = 1, nb
      call build_band(grid, b, nsing)
      ncell = ncell + grid%blk(b)%cut_band%ncell
      nunit = nunit + grid%blk(b)%cut_band%nunit
      npt   = npt + grid%blk(b)%cut_band%pt_first(grid%blk(b)%cut_band%nunit + 1) - 1
      ntg   = ntg + grid%blk(b)%cut_band%tg_first(grid%blk(b)%cut_band%nunit + 1) - 1
    enddo
    ! the owner's cells that hold pieces, in the order of their first piece
    allocate(grid%cut%pc_hc(grid%cut%npiece), grid%cut%hc(4, grid%cut%npiece))
    allocate(hmap(nb))
    grid%cut%nhc = 0
    do q = 1, grid%cut%npiece
      b = grid%cut%pc_h(1, q) ; i = grid%cut%pc_h(2, q) ; j = grid%cut%pc_h(3, q) ; k = grid%cut%pc_h(4, q)
      if (.not. allocated(hmap(b)%at)) &
        allocate(hmap(b)%at(grid%blk(b)%dim(1), grid%blk(b)%dim(2), grid%blk(b)%dim(3)), source=0)
      if (hmap(b)%at(i, j, k) == 0) then
        grid%cut%nhc = grid%cut%nhc + 1
        grid%cut%hc(:, grid%cut%nhc) = [b, i, j, k]
        hmap(b)%at(i, j, k) = grid%cut%nhc
      endif
      grid%cut%pc_hc(q) = hmap(b)%at(i, j, k)
    enddo
    grid%cut%hc = grid%cut%hc(:, 1:grid%cut%nhc)
    allocate(grid%cut%hc_g(ncond_max, 3, grid%cut%nhc), source=0._R8)
    if (mpi_is_root) write(*,'(A,6(I0,A))') ' Cut-overlap, second order: ', ncell, ' band cells in ', nunit, &
      ' units, ', npt, ' least-squares points, ', ntg, ' limiter points, ', nsing, ' units at first order (no '// &
      'spread of points), ', grid%cut%nhc, ' owner cells with pieces'

  end subroutine setup_cut_band


  !> The 24-tetrahedron centroid of cell (i, j, k) of block b, a ghost cell across one face too (its nodes are ICE's
  !> ghost node layer)
  function x24(grid, b, i, j, k) result(x)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Mod_Metrics,      only: cell_centroid24
    implicit none
    type(ICE_domain_type), intent(in) :: grid
    integer(I4),           intent(in) :: b, i, j, k
    real(R8) :: x(3), r(3,8), v
    integer(I4) :: a, bb, c
    do c = 0, 1 ; do bb = 0, 1 ; do a = 0, 1
      r(:, 1 + a + 2*bb + 4*c) = grid%blk(b)%node(i - 1 + a, j - 1 + bb, k - 1 + c)%c
    enddo ; enddo ; enddo
    call cell_centroid24(r, x, v)
  end function x24


  !> The mean of the four nodes of face f (1 to 6: -i, +i, -j, +j, -k, +k) of cell (i, j, k) of block b
  function face_centre(grid, b, i, j, k, f) result(x)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    implicit none
    type(ICE_domain_type), intent(in) :: grid
    integer(I4),           intent(in) :: b, i, j, k, f
    real(R8) :: x(3)
    integer(I4) :: d, lo(3), s, t, e(3), u(3), w(3)
    d = (f + 1)/2
    lo = [i - 1, j - 1, k - 1]
    if (mod(f, 2) == 0) lo(d) = lo(d) + 1
    u = 0 ; w = 0
    u(mod(d, 3) + 1) = 1
    w(mod(d + 1, 3) + 1) = 1
    x = 0._R8
    do t = 0, 1 ; do s = 0, 1
      e = lo + s*u + t*w
      x = x + grid%blk(b)%node(e(1), e(2), e(3))%c
    enddo ; enddo
    x = 0.25_R8*x
  end function face_centre


  !> The position of the ghost cell of record n (family 1's; an inlet's from the records of every family), when no other
  !> record gave it one: a mirror face (200, 300, 301), an extrapolation face (400) or an inlet (401 to 403) of no mass
  !> flux in any family the image of its cell's position across the face's plane (these ghosts copy or mirror their
  !> cell, a cut cell's open part too: at the ghost cell's own centroid or at the face's centre they would stand off
  !> that part); any other inlet the face's centre, where its injected state stands (while drops leave through it, its
  !> ghost copies the cell there); a connection or a periodic face (101, 201) its source cell's position carried from
  !> the source's face to this one; any other its own 24-tetrahedron centroid
  subroutine ghost_position(grid, n)
    use ICE_Global_m,         only: ndir, guide, ngroups
    use ICE_Advanced_Types_m, only: ICE_domain_type
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(I4),           intent(in)    :: n
    integer(I4) :: b, i, j, k, f, ig, jg, kg, d, fi(3)
    real(R8)    :: xf(3), xs(3), nrm(3)
    logical     :: image
    b = grid%bc(n)%b ; i = grid%bc(n)%i ; j = grid%bc(n)%j ; k = grid%bc(n)%k ; f = grid%bc(n)%f
    d = (f + 1)/2
    if (d > ndir) return
    ig = i - guide(f, 1) ; jg = j - guide(f, 2) ; kg = k - guide(f, 3)
    if (.not. ieee_is_nan(grid%blk(b)%cut_x(1, ig, jg, kg))) return
    xf = face_centre(grid, b, i, j, k, f)
    image = .false.
    select case (grid%bc(n)%type)
      case (200, 300, 301, 400)
        image = .true.
      case (401:403)
        image = .not. any(grid%bc(n:n+ngroups-1)%massflux /= 0._R8)
        if (.not. image) grid%blk(b)%cut_x(:, ig, jg, kg) = xf
      case (101, 201)
        grid%blk(b)%cut_x(:, ig, jg, kg) = grid%blk(grid%bc(n)%bs)%cut_x(:, grid%bc(n)%is, grid%bc(n)%js, &
                                           grid%bc(n)%ks) + xf - face_centre(grid, grid%bc(n)%bs, grid%bc(n)%is, &
                                           grid%bc(n)%js, grid%bc(n)%ks, grid%bc(n)%fs)
      case default
        grid%blk(b)%cut_x(:, ig, jg, kg) = x24(grid, b, ig, jg, kg)
    end select
    if (image) then
      fi = [i, j, k]
      if (mod(f, 2) == 1) fi(d) = fi(d) - 1
      nrm = grid%blk(b)%dir(d)%f(fi(1), fi(2), fi(3))%N
      xs  = grid%blk(b)%cut_x(:, i, j, k)
      grid%blk(b)%cut_x(:, ig, jg, kg) = xs - 2._R8*dot_product(xs - xf, nrm)*nrm
    endif
  end subroutine ghost_position


  !> The band of block b: its cells, numbered in (k, j, i) order, and its units (a group, at its holder, or a cell),
  !> with their least-squares points and weights and their limiter points. nsing counts the units whose points have no
  !> spread in the directions of the mesh (left at first order)
  subroutine build_band(grid, b, nsing)
    use ICE_Global_m,         only: ndir, ncond_max, ngroups
    use ICE_Advanced_Types_m, only: ICE_domain_type
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(I4),           intent(in)    :: b
    integer(I4),           intent(inout) :: nsing
    integer(I4) :: ni, nj, nk, i, j, k, di, dj, dk, dkm, s, u, e, m, n, f, d, q, r, c(3), v(3), mem(3,2), nm, nout
    integer(I4) :: npt, ntg, mpt, mtg, fi(3), src(3), cr(3), nimg
    logical,     allocatable :: special(:,:,:)
    integer(I4), allocatable :: qmap(:,:,:), ptv(:,:), ptv_all(:,:), pts(:,:), pcr(:,:), pti_all(:), img_all(:,:)
    integer(I4), allocatable :: rec1(:,:,:,:)
    real(R8),    allocatable :: ptd(:,:), pc_all(:,:), tg_all(:,:)
    real(R8)    :: xc(3), dx(3), w, A(3,3), Ai(3,3), det, tr, nrm(3), xi(3)
    logical     :: dup

    ni = grid%blk(b)%dim(1) ; nj = grid%blk(b)%dim(2) ; nk = grid%blk(b)%dim(3)
    dkm = 1
    if (ndir < 3) dkm = 0
    allocate(grid%blk(b)%cut_bidx(ni, nj, nk), source=0)
    allocate(grid%blk(b)%cut_band)
    allocate(special(0:ni+1, 0:nj+1, 0:nk+1), source=.false.)
    do k = 1, nk ; do j = 1, nj ; do i = 1, ni
      special(i, j, k) = grid%blk(b)%cut_cls(i, j, k) /= 0 .or. grid%blk(b)%cut_mate(1, i, j, k) /= 0
    enddo ; enddo ; enddo
    s = 0
    do k = 1, nk ; do j = 1, nj ; do i = 1, ni
      if (grid%blk(b)%cut_cls(i, j, k) == 2) cycle
      if (.not. any(special(i-1:i+1, j-1:j+1, max(k-dkm, 0):min(k+dkm, nk+1)))) cycle
      s = s + 1
      grid%blk(b)%cut_bidx(i, j, k) = s
    enddo ; enddo ; enddo
    associate (band => grid%blk(b)%cut_band)
    band%ncell = s
    allocate(band%unit_of(s), source=0)
    allocate(band%xf(3, 6, s))
    ! the units: a cell that holds its own state, in (k, j, i) order; the other member of a group takes its holder's
    u = 0
    do k = 1, nk ; do j = 1, nj ; do i = 1, ni
      s = grid%blk(b)%cut_bidx(i, j, k)
      if (s == 0) cycle
      if (any(grid%blk(b)%cut_hold(:, i, j, k) /= [i, j, k])) cycle
      u = u + 1
      band%unit_of(s) = u
    enddo ; enddo ; enddo
    band%nunit = u
    allocate(band%rep(3, u), band%xc(3, u), band%pt_first(u + 1), band%tg_first(u + 1))
    do k = 1, nk ; do j = 1, nj ; do i = 1, ni
      s = grid%blk(b)%cut_bidx(i, j, k)
      if (s == 0) cycle
      c = grid%blk(b)%cut_hold(:, i, j, k)
      if (any(c /= [i, j, k])) band%unit_of(s) = band%unit_of(grid%blk(b)%cut_bidx(c(1), c(2), c(3)))
      if (all(c == [i, j, k])) then
        band%rep(:, band%unit_of(s)) = [i, j, k]
        band%xc(:, band%unit_of(s)) = grid%blk(b)%cut_x(:, i, j, k)
      endif
      ! the points of its faces: the node means, the open centroids of the listed ones below
      do f = 1, 6
        band%xf(:, f, s) = face_centre(grid, b, i, j, k, f)
      enddo
    enddo ; enddo ; enddo
    do n = 1, grid%cut%nface
      if (grid%cut%face(1, n) /= b) cycle
      d = grid%cut%face(2, n)
      c = grid%cut%face(3:5, n)
      if (c(d) >= 1) then
        s = grid%blk(b)%cut_bidx(c(1), c(2), c(3))
        if (s > 0) band%xf(:, 2*d, s) = grid%cut%face_x(:, n)
      endif
      c(d) = c(d) + 1
      if (c(d) <= grid%blk(b)%dim(d)) then
        s = grid%blk(b)%cut_bidx(c(1), c(2), c(3))
        if (s > 0) band%xf(:, 2*d - 1, s) = grid%cut%face_x(:, n)
      endif
    enddo
    ! the cut cells of the block, by their number in the cut file (their pieces)
    allocate(qmap(ni, nj, nk), source=0)
    do q = 1, grid%cut%ncut
      if (grid%cut%cut(1, q) == b) qmap(grid%cut%cut(2, q), grid%cut%cut(3, q), grid%cut%cut(4, q)) = q
    enddo

    ! the points and limiter points of each unit
    mpt = 64*max(band%nunit, 1)
    mtg = 16*max(band%nunit, 1)
    allocate(ptv_all(3, mpt), pc_all(3, mpt), tg_all(3, mtg), ptv(3, 64), ptd(3, 64), pts(3, 64), pcr(3, 64))
    allocate(pti_all(mpt), img_all(3, 16))
    ! the records of family 1 of the block's boundary cells, by face
    allocate(rec1(6, ni, nj, nk), source=0)
    do n = 1, size(grid%bc), ngroups
      if (grid%bc(n)%b == b) rec1(grid%bc(n)%f, grid%bc(n)%i, grid%bc(n)%j, grid%bc(n)%k) = n
    enddo
    npt = 0 ; ntg = 0 ; nimg = 0
    do u = 1, band%nunit
      band%pt_first(u) = npt + 1
      band%tg_first(u) = ntg + 1
      c = band%rep(:, u)
      xc = band%xc(:, u)
      nm = 1
      mem(:, 1) = c
      if (grid%blk(b)%cut_mate(1, c(1), c(2), c(3)) /= 0) then
        nm = 2
        mem(:, 2) = grid%blk(b)%cut_mate(:, c(1), c(2), c(3))
      endif
      ! the points: the neighbours of the members (in-plane on a 2-D mesh), not a member, a group once (at its
      ! holder), each value once; a ghost cell across one face of the block as its record fills it, one across an edge
      ! or a corner as the image of the block's cell through every face crossed when each is a mirror face (200, 300,
      ! 301), left out otherwise
      m = 0
      do e = 1, nm
        do dk = -dkm, dkm ; do dj = -1, 1 ; do di = -1, 1
          if (di == 0 .and. dj == 0 .and. dk == 0) cycle
          v = mem(:, e) + [di, dj, dk]
          if (nm == 2) then
            if (all(v == mem(:, 3 - e))) cycle
          endif
          nout = count(v < 1 .or. v > grid%blk(b)%dim)
          src = v
          cr = 0
          if (nout > 1) then
            if (.not. edge_image(v, src, cr, xi)) cycle
            dx = xi - xc
          else
            dx = grid%blk(b)%cut_x(:, v(1), v(2), v(3)) - xc
          endif
          if (any(ieee_is_nan(dx))) cycle
          if (nout == 0) then
            if (grid%blk(b)%cut_mate(1, v(1), v(2), v(3)) /= 0) v = grid%blk(b)%cut_hold(:, v(1), v(2), v(3))
            src = v
          endif
          dup = .false.
          do n = 1, m
            if (all(ptv(:, n) == v)) dup = .true.
          enddo
          if (dup) cycle
          if (.not. norm2(dx) > 0._R8) cycle
          m = m + 1
          ptv(:, m) = v
          pts(:, m) = src
          pcr(:, m) = cr
          ptd(:, m) = dx
        enddo ; enddo ; enddo
      enddo
      ! the weighted normal equations, w = 1/|d|^2; on a 2-D mesh the component normal to its plane held 0
      A = 0._R8
      do n = 1, m
        w = 1._R8/dot_product(ptd(:, n), ptd(:, n))
        do d = 1, 3
          A(:, d) = A(:, d) + w*ptd(:, n)*ptd(d, n)
        enddo
      enddo
      tr = A(1, 1) + A(2, 2) + A(3, 3)
      if (ndir < 3) then
        nrm = grid%blk(b)%dir(3)%f(c(1), c(2), c(3) - 1)%N + grid%blk(b)%dir(3)%f(c(1), c(2), c(3))%N
        if (norm2(nrm) > 0._R8) then
          nrm = nrm/norm2(nrm)
        else
          nrm = [0._R8, 0._R8, 1._R8]
        endif
        do d = 1, 3
          A(:, d) = A(:, d) + tr*nrm*nrm(d)
        enddo
        tr = 2._R8*tr
      endif
      call inverse3(A, Ai, det)
      if (.not. (abs(det) > 1.e-10_R8*(tr/3._R8)**3)) then
        nsing = nsing + 1
        m = 0
      endif
      if (npt + m > mpt) call grow_pts()
      do n = 1, m
        w = 1._R8/dot_product(ptd(:, n), ptd(:, n))
        ptv_all(:, npt + n) = pts(:, n)
        pc_all(:, npt + n) = w*matmul(Ai, ptd(:, n))
        pti_all(npt + n) = 0
        if (pcr(1, n) > 0) then
          if (nimg + 1 > size(img_all, 2)) call grow_img()
          nimg = nimg + 1
          img_all(:, nimg) = pcr(:, n)
          pti_all(npt + n) = nimg
        endif
      enddo
      npt = npt + m
      ! the limiter points: the centroids of the members' open faces (not the face between them) and pieces
      do e = 1, nm
        s = grid%blk(b)%cut_bidx(mem(1, e), mem(2, e), mem(3, e))
        do f = 1, 2*ndir
          d = (f + 1)/2
          fi = mem(:, e)
          if (nm == 2) then
            v = mem(:, e)
            v(d) = mem(d, e) - 1 + 2*mod(f + 1, 2)
            if (all(v == mem(:, 3 - e))) cycle
          endif
          if (mod(f, 2) == 1) fi(d) = fi(d) - 1
          if (.not. grid%blk(b)%dir(d)%f(fi(1), fi(2), fi(3))%A > 0._R8) cycle
          call add_tg(band%xf(:, f, s) - xc)
        enddo
        q = qmap(mem(1, e), mem(2, e), mem(3, e))
        if (q == 0) cycle
        do r = grid%cut%cell_first(q), grid%cut%cell_first(q + 1) - 1
          call add_tg(grid%cut%pc_x(:, grid%cut%cell_pc(r)) - xc)
        enddo
      enddo
    enddo
    band%pt_first(band%nunit + 1) = npt + 1
    band%tg_first(band%nunit + 1) = ntg + 1
    band%pt = ptv_all(:, 1:npt)
    band%pt_img = pti_all(1:npt)
    band%img_rec = img_all(:, 1:nimg)
    band%pc = pc_all(:, 1:npt)
    band%tg = tg_all(:, 1:ntg)
    allocate(band%grad(ncond_max, 3, band%nunit), source=0._R8)
    end associate

  contains

    !> Neighbour v of the block, across an edge or a corner: the cell src of the block across those faces from it, the
    !> family-1 records cr of src's faces crossed, along i, j, k, and the image xi of src's position through each in
    !> turn; false when a face crossed is not a mirror face (200, 300, 301)
    logical function edge_image(v, src, cr, xi)
      integer(I4), intent(in)  :: v(3)
      integer(I4), intent(out) :: src(3), cr(3)
      real(R8),    intent(out) :: xi(3)
      integer(I4) :: a, f, nc, nr, fa(3)
      real(R8)    :: xf(3), nrm(3)
      edge_image = .false.
      src = min(max(v, 1), grid%blk(b)%dim)
      cr = 0
      nc = 0
      xi = grid%blk(b)%cut_x(:, src(1), src(2), src(3))
      do a = 1, 3
        if (v(a) >= 1 .and. v(a) <= grid%blk(b)%dim(a)) cycle
        f = 2*a
        if (v(a) < 1) f = 2*a - 1
        nr = rec1(f, src(1), src(2), src(3))
        if (nr == 0) return
        if (.not. any(grid%bc(nr)%type == [200, 300, 301])) return
        nc = nc + 1
        cr(nc) = nr
        fa = src
        if (mod(f, 2) == 1) fa(a) = fa(a) - 1
        nrm = grid%blk(b)%dir(a)%f(fa(1), fa(2), fa(3))%N
        xf = face_centre(grid, b, src(1), src(2), src(3), f)
        xi = xi - 2._R8*dot_product(xi - xf, nrm)*nrm
      enddo
      edge_image = .true.
    end function edge_image

    subroutine grow_img()
      integer(I4), allocatable :: i2(:,:)
      allocate(i2(3, 2*size(img_all, 2)))
      i2(:, 1:nimg) = img_all(:, 1:nimg)
      call move_alloc(i2, img_all)
    end subroutine grow_img

    subroutine add_tg(off)
      real(R8), intent(in) :: off(3)
      real(R8), allocatable :: t2(:,:)
      if (ntg + 1 > size(tg_all, 2)) then
        allocate(t2(3, 2*size(tg_all, 2)))
        t2(:, 1:ntg) = tg_all(:, 1:ntg)
        call move_alloc(t2, tg_all)
      endif
      ntg = ntg + 1
      tg_all(:, ntg) = off
    end subroutine add_tg

    subroutine grow_pts()
      integer(I4), allocatable :: i2(:,:), i1(:)
      real(R8),    allocatable :: r2(:,:)
      mpt = 2*mpt + m
      allocate(i2(3, mpt), r2(3, mpt), i1(mpt))
      i2(:, 1:npt) = ptv_all(:, 1:npt)
      r2(:, 1:npt) = pc_all(:, 1:npt)
      i1(1:npt) = pti_all(1:npt)
      call move_alloc(i2, ptv_all)
      call move_alloc(r2, pc_all)
      call move_alloc(i1, pti_all)
    end subroutine grow_pts

  end subroutine build_band


  !> The inverse Ai of a 3 x 3 matrix A and its determinant (Ai left 0 when det is 0)
  pure subroutine inverse3(A, Ai, det)
    real(R8), intent(in)  :: A(3,3)
    real(R8), intent(out) :: Ai(3,3), det
    Ai(1,1) =  A(2,2)*A(3,3) - A(2,3)*A(3,2)
    Ai(1,2) = -(A(1,2)*A(3,3) - A(1,3)*A(3,2))
    Ai(1,3) =  A(1,2)*A(2,3) - A(1,3)*A(2,2)
    Ai(2,1) = -(A(2,1)*A(3,3) - A(2,3)*A(3,1))
    Ai(2,2) =  A(1,1)*A(3,3) - A(1,3)*A(3,1)
    Ai(2,3) = -(A(1,1)*A(2,3) - A(1,3)*A(2,1))
    Ai(3,1) =  A(2,1)*A(3,2) - A(2,2)*A(3,1)
    Ai(3,2) = -(A(1,1)*A(3,2) - A(1,2)*A(3,1))
    Ai(3,3) =  A(1,1)*A(2,2) - A(1,2)*A(2,1)
    det = A(1,1)*Ai(1,1) + A(1,2)*Ai(2,1) + A(1,3)*Ai(3,1)
    if (det /= 0._R8) then
      Ai = Ai/det
    else
      Ai = 0._R8
    endif
  end subroutine inverse3


  !> The gradients of the stage of family p: every band unit's (least squares, limited) and every owner cell's that
  !> holds pieces (index slopes). After the ghost fill, before any face, record or piece reads them (compute_bound).
  !> Each unit and each cell is written by one thread, from states only: the same bits for any thread count.
  subroutine cut_band_stage(grid, p)
    use ICE_Global_m,         only: ncond, mat_of, solid_of
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: obj_condensed
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(I4),           intent(in)    :: p
    integer(I4) :: b, u, h, nc

    nc = ncond(p)
    !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(b, u, h)
    do b = 1, grid%nb
      !$OMP DO SCHEDULE(DYNAMIC, 16)
      do u = 1, grid%blk(b)%cut_band%nunit
        call unit_gradient(grid%blk(b), grid%bc, p, nc, u, obj_condensed(mat_of(p)), solid_of(p))
      enddo
      !$OMP END DO NOWAIT
    enddo
    !$OMP DO SCHEDULE(DYNAMIC, 16)
    do h = 1, grid%cut%nhc
      call owner_gradient(grid, p, nc, h, obj_condensed(mat_of(p)), solid_of(p))
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

  end subroutine cut_band_stage


  !> Unit u of a block's band, family p: the gradient of its state (of T_liq for a solidifying family, as ICE's MUSCL
  !> reconstructs it), sum_n pc(:, n) (U_n - U_c); each variable's limited by Barth and Jespersen so that its value
  !> at every limiter point lies between the smallest and the largest of the unit's and its points' values, the
  !> density's also so that it stays in [0, 2 rho_c] there. Zero when the unit or one of its points is empty. A point
  !> that is an image through mirror faces takes its cell's state mirrored across each face whose record's rule
  !> mirrors (ghost_rule, at the cell's normal velocity), as that face's ghost cell would.
  subroutine unit_gradient(blk, bc, p, nc, u, mat, solid)
    use ICE_Global_m,         only: rho_empty, ncond_max, nbase
    use ICE_Advanced_Types_m, only: ICE_block_type, ICE_bc_type
    use ICE_Config_Types_m,   only: condensed_phase_t
    use ICE_Lib_Solid,        only: to_liquid_temperature
    use ICE_Lib_Ghost,        only: ghost_rule, GHOST_MIRROR
    use ICE_Lib_AG,           only: mirror_tensor_AG
    implicit none
    type(ICE_block_type),    intent(inout) :: blk
    type(ICE_bc_type),       intent(in)    :: bc(:)
    integer(I4),             intent(in)    :: p, nc, u
    type(condensed_phase_t), intent(in)    :: mat
    logical,                 intent(in)    :: solid
    real(R8)    :: qc(ncond_max), qn(ncond_max), qmin(ncond_max), qmax(ncond_max), g(ncond_max, 3), proj, alpha, amax
    real(R8)    :: nrm(3)
    integer(I4) :: n, t, v, a, ri, rj, rk, pi, pj, pk, e, nr, d, fa(3)

    blk%cut_band%grad(1:nc, :, u) = 0._R8
    ri = blk%cut_band%rep(1, u) ; rj = blk%cut_band%rep(2, u) ; rk = blk%cut_band%rep(3, u)
    qc(1:nc) = blk%cond_phase(p)%prim(1:nc, ri, rj, rk)
    if (.not. qc(1) > rho_empty) return
    if (blk%cut_band%pt_first(u + 1) == blk%cut_band%pt_first(u)) return
    if (solid) call to_liquid_temperature(qc(1:nc), mat)
    qmin(1:nc) = qc(1:nc)
    qmax(1:nc) = qc(1:nc)
    g(1:nc, :) = 0._R8
    do n = blk%cut_band%pt_first(u), blk%cut_band%pt_first(u + 1) - 1
      pi = blk%cut_band%pt(1, n) ; pj = blk%cut_band%pt(2, n) ; pk = blk%cut_band%pt(3, n)
      qn(1:nc) = blk%cond_phase(p)%prim(1:nc, pi, pj, pk)
      if (blk%cut_band%pt_img(n) > 0) then
        do e = 1, 3
          nr = blk%cut_band%img_rec(e, blk%cut_band%pt_img(n))
          if (nr == 0) exit
          nr = nr + p - 1
          d = (bc(nr)%f + 1)/2
          fa = [bc(nr)%i, bc(nr)%j, bc(nr)%k]
          if (mod(bc(nr)%f, 2) == 1) fa(d) = fa(d) - 1
          nrm = blk%dir(d)%f(fa(1), fa(2), fa(3))%N
          if (ghost_rule(bc(nr), dot_product(blk%cond_phase(p)%prim(2:4, pi, pj, pk), nrm)) /= GHOST_MIRROR) cycle
          qn(2:4) = qn(2:4) - 2._R8*dot_product(qn(2:4), nrm)*nrm
          if (nbase(p) == 12) qn(5:10) = mirror_tensor_AG(qn(5:10), nrm)
        enddo
      endif
      if (.not. qn(1) > rho_empty) return
      if (solid) call to_liquid_temperature(qn(1:nc), mat)
      do a = 1, 3
        g(1:nc, a) = g(1:nc, a) + blk%cut_band%pc(a, n)*(qn(1:nc) - qc(1:nc))
      enddo
      qmin(1:nc) = min(qmin(1:nc), qn(1:nc))
      qmax(1:nc) = max(qmax(1:nc), qn(1:nc))
    enddo
    do v = 1, nc
      alpha = 1._R8
      amax  = 0._R8
      do t = blk%cut_band%tg_first(u), blk%cut_band%tg_first(u + 1) - 1
        proj = dot_product(g(v, :), blk%cut_band%tg(:, t))
        if (proj > 0._R8) then
          alpha = min(alpha, (qmax(v) - qc(v))/proj)
        elseif (proj < 0._R8) then
          alpha = min(alpha, (qmin(v) - qc(v))/proj)
        endif
        amax = max(amax, abs(proj))
      enddo
      if (v == 1 .and. amax > 0._R8) alpha = min(alpha, qc(1)/amax)
      alpha = max(0._R8, alpha)
      blk%cut_band%grad(v, :, u) = alpha*g(v, :)
    enddo

  end subroutine unit_gradient


  !> Owner cell h holding pieces, family p: per direction of the mesh ICE's MUSCL slope of the cell (the limiter of its
  !> slopes to the cells before and after it, within slope_bounds, as the cell's own side of its upper face), zero when
  !> one of the three cells is empty, as a derivative along the index (times the cell's length) through the rows of the
  !> cell metric: the gradient of its state (of T_liq for a solidifying family). A first ghost holding an injected state
  !> sits on the face (length 0), as in face_flux.
  subroutine owner_gradient(grid, p, nc, h, mat, solid)
    use ICE_Global_m,         only: rho_empty, ncond_max, ndir
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: condensed_phase_t
    use ICE_Lib_Solid,        only: to_liquid_temperature
    use ICE_Lib_Limiters,     only: limiter
    use ICE_Lib_Reconstruction, only: slope_bounds
    implicit none
    type(ICE_domain_type),   intent(inout) :: grid
    integer(I4),             intent(in)    :: p, nc, h
    type(condensed_phase_t), intent(in)    :: mat
    logical,                 intent(in)    :: solid
    real(R8)    :: qc(ncond_max), ql(ncond_max), qu(ncond_max), g(ncond_max, 3), l0, lm, lp, dl0, dl1, dll
    real(R8)    :: cxl, cyl, cxr, cyr, sl
    integer(I4) :: hb, hi, hj, hk, d, v, lo(3), up(3)

    hb = grid%cut%hc(1, h) ; hi = grid%cut%hc(2, h) ; hj = grid%cut%hc(3, h) ; hk = grid%cut%hc(4, h)
    qc(1:nc) = grid%blk(hb)%cond_phase(p)%prim(1:nc, hi, hj, hk)
    if (solid) call to_liquid_temperature(qc(1:nc), mat)
    g(1:nc, :) = 0._R8
    do d = 1, ndir
      lo = [hi, hj, hk] ; lo(d) = lo(d) - 1
      up = [hi, hj, hk] ; up(d) = up(d) + 1
      ql(1:nc) = grid%blk(hb)%cond_phase(p)%prim(1:nc, lo(1), lo(2), lo(3))
      qu(1:nc) = grid%blk(hb)%cond_phase(p)%prim(1:nc, up(1), up(2), up(3))
      if (.not. (qc(1) > rho_empty .and. ql(1) > rho_empty .and. qu(1) > rho_empty)) cycle
      if (solid) then
        call to_liquid_temperature(ql(1:nc), mat)
        call to_liquid_temperature(qu(1:nc), mat)
      endif
      l0 = grid%blk(hb)%dl(hi, hj, hk)%c(d)
      lm = grid%blk(hb)%dl(lo(1), lo(2), lo(3))%c(d)
      lp = grid%blk(hb)%dl(up(1), up(2), up(3))%c(d)
      if (grid%blk(hb)%cond_phase(p)%inj(lo(1), lo(2), lo(3))) lm = 0._R8
      if (grid%blk(hb)%cond_phase(p)%inj(up(1), up(2), up(3))) lp = 0._R8
      dl0 = 0.5_R8*(lm + l0)
      dl1 = 0.5_R8*(l0 + lp)
      dll = 0.5_R8*l0
      call slope_bounds(dl0, dl1, dl1, dll, dll, cxl, cyl, cxr, cyr)
      do v = 1, nc
        sl = limiter((qu(v) - qc(v))/dl1, (qc(v) - ql(v))/dl0, cxl, cyl)
        g(v, :) = g(v, :) + sl*l0*grid%blk(hb)%M(hi, hj, hk)%c(d, :)
      enddo
    enddo
    grid%cut%hc_g(1:nc, :, h) = g(1:nc, :)

  end subroutine owner_gradient


  !> The state q at the point x of band cell s of block blk, family p: its unit's state plus lim times its gradient
  !> (lim from beta, halved while check_prim refuses the state, the unit's state itself below 1e-18), as ICE's MUSCL
  !> halves a face's slopes. A unit at first order gives its state as it is.
  subroutine band_state(blk, p, nc, s, x, beta, mat, solid, q)
    use ICE_Global_m,         only: ncond_max
    use ICE_Advanced_Types_m, only: ICE_block_type
    use ICE_Config_Types_m,   only: condensed_phase_t
    implicit none
    type(ICE_block_type),    intent(in)  :: blk
    integer(I4),             intent(in)  :: p, nc, s
    real(R8),                intent(in)  :: x(3), beta
    type(condensed_phase_t), intent(in)  :: mat
    logical,                 intent(in)  :: solid
    real(R8),                intent(out) :: q(:)
    integer(I4) :: u, ri, rj, rk

    u = blk%cut_band%unit_of(s)
    ri = blk%cut_band%rep(1, u) ; rj = blk%cut_band%rep(2, u) ; rk = blk%cut_band%rep(3, u)
    call slope_state(blk%cond_phase(p)%prim(1:nc, ri, rj, rk), blk%cut_band%grad(1:nc, :, u), x - blk%cut_band%xc(:, u), &
                     beta, mat, solid, q(1:nc))

  end subroutine band_state


  !> The state q of the owner's cell at piece pc's centroid, family p: as band_state, from the cell's gradient of the
  !> stage and its position
  subroutine owner_state(grid, p, nc, pc, beta, mat, solid, q)
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: condensed_phase_t
    implicit none
    type(ICE_domain_type),   intent(in)  :: grid
    integer(I4),             intent(in)  :: p, nc, pc
    real(R8),                intent(in)  :: beta
    type(condensed_phase_t), intent(in)  :: mat
    logical,                 intent(in)  :: solid
    real(R8),                intent(out) :: q(:)
    integer(I4) :: h, hb, hi, hj, hk

    h = grid%cut%pc_hc(pc)
    hb = grid%cut%hc(1, h) ; hi = grid%cut%hc(2, h) ; hj = grid%cut%hc(3, h) ; hk = grid%cut%hc(4, h)
    call slope_state(grid%blk(hb)%cond_phase(p)%prim(1:nc, hi, hj, hk), grid%cut%hc_g(1:nc, :, h), &
                     grid%cut%pc_x(:, pc) - grid%blk(hb)%cut_x(:, hi, hj, hk), beta, mat, solid, q(1:nc))

  end subroutine owner_state


  !> The state prim + lim g . dx (in T_liq for a solidifying family), lim from beta halved while check_prim refuses
  !> it, prim itself below 1e-18 or when g is zero
  subroutine slope_state(prim, g, dx, beta, mat, solid, q)
    use ICE_Global_m,         only: ncond_max
    use ICE_Config_Types_m,   only: condensed_phase_t
    use ICE_Lib_Model,        only: check_prim
    use ICE_Lib_Solid,        only: to_liquid_temperature, from_liquid_temperature
    implicit none
    real(R8),                intent(in)  :: prim(:), g(:,:), dx(3), beta
    type(condensed_phase_t), intent(in)  :: mat
    logical,                 intent(in)  :: solid
    real(R8),                intent(out) :: q(:)
    real(R8)    :: qc(ncond_max), lim
    integer(I4) :: nc

    nc = size(prim)
    if (all(g == 0._R8)) then
      q(1:nc) = prim
      return
    endif
    qc(1:nc) = prim
    if (solid) call to_liquid_temperature(qc(1:nc), mat)
    lim = beta
    do
      q(1:nc) = qc(1:nc) + lim*matmul(g, dx)
      if (solid) call from_liquid_temperature(q(1:nc), mat)
      if (check_prim(q(1:nc))) exit
      lim = 0.5_R8*lim
      if (lim < 1.e-18_R8) then
        q(1:nc) = prim
        exit
      endif
    enddo

  end subroutine slope_state

end module ICE_Mod_CutBand

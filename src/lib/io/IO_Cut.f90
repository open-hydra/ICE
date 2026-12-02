!> The cut file of a mesh with cut-overlap boundaries (codes 105 and 106 of bc.txt), INPUT/<prefix>cut.txt, which ATLAS's
!> BCB writes beside bc.txt for the faces declared chimera-cut. An owner block H covers part of a cut block G: the cells
!> of G inside H are retired (filled from H, never updated), those crossed by a face of H are cut (their open part only;
!> one with less than half of its volume open is merged with a face neighbour into a group), and the flux through H's
!> face is one flux per piece, the part of one 105 facelet of H inside one cut cell of G. Lines of blank-separated
!> numbers, one record per line:
!>
!>   CUT 1                          the format version
!>   # ...                          a free comment
!>   PAIRS np                       then np lines:  H G ratio n_coarser
!>   CELLS nc                       then nc lines:  block i j k class group V_open xc yc zc
!>   FACES nf                       then nf lines:  block d i j k Sx Sy Sz xf yf zf
!>   PIECES npc                     then npc lines: Hb Hi Hj Hk Hf Gb Gi Gj Gk Sx Sy Sz xp yp zp
!>   RETIRED nr                     then per retired cell the line block i j k nd and nd lines Hb Hi Hj Hk weight
!>
!> A cut cell (class 1) gives its open volume and centroid; a retired cell (class 2) the position its donors fill; an
!> active cell (class 0) is listed only as the other member of a group (its volume and centre). Every cell listed is a
!> cell of the cut block of a pair. A listed face, between cell index n and n+1 along d (n = 0 and N_d are the block's
!> boundary faces), is a face of a cut cell that H covers in part (its open area vector, along +d, and the centroid of
!> its open part) or whole (a zero vector), or of a retired cell: every face between a retired cell and an active or
!> cut cell of its block is listed, closed. A piece's area vector points out of H, into the open part of the cut cell.
!> No donor of a retired cell or of a 106 record is a retired cell, or a ghost cell of a cut or retired cell (chained
!> pairs). Group ids are numbered over the whole mesh.
module ICE_IO_Cut
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  implicit none
  private

  public :: Setup_Cut

  !> A cut cell closes when its open faces, outward, minus its pieces sum to at most this, in h^2: h the cube root of
  !> the cell's volume on a 3-D mesh, sqrt(V / t) on a 2-D one (t the mean length of its four k edges), the size ATLAS's
  !> own closure is measured against
  real(R8), parameter :: closure_tol = 1.e-9_R8
  !> Cells of open fraction 0.5 up to round-off: the writer merges below 0.5 - 1e-12 of its own volumes; the fraction is
  !> recomputed here from the printed open volume over ICE's volume, so the checks that a fraction is not below one half
  !> carry this band
  real(R8), parameter :: merge_band = 1.e-9_R8
  !> Donor weights sum to 1 per ghost layer or retired cell to this
  real(R8), parameter :: weight_tol = 1.e-12_R8
  !> An open volume exceeds ICE's volume of its cell by at most this fraction of it: the writer's round-off grows with
  !> the size of the coordinates, which a fully open cell far from the origin carries into its volume
  real(R8), parameter :: volume_tol = 1.e-9_R8

  type :: map3_type
    integer(I4), allocatable :: at(:,:,:)
  end type map3_type
  type :: map2_type
    integer(I4), allocatable :: at(:,:)
  end type map2_type

contains

  !> Read and check INPUT/<prefix>cut.txt against the mesh and the records of the fine level's BC file (Setup_BC), store
  !> it on the blocks and in grid%cut, and replace the volume of every cut cell by its open volume and the area and
  !> normal of every listed face by those of its open part (a closed face: area 0, its normal kept). After
  !> setup_metrics and Setup_BC, on the fine level: the checks read the whole cells' volumes and faces before they are
  !> replaced. Without a cut-overlap record and without the file it does nothing. One without the other, a run of more
  !> than one grid level or MPI rank, and every inconsistency of the file stop the setup, naming the file, the line or
  !> the record and the cell.
  subroutine Setup_Cut(grid)
    use ICE_Global_m,         only: ICE_phase_prefix, ngroups, ncond_max
    use ICE_Advanced_Types_m, only: ICE_domain_type
    use ICE_Config_Types_m,   only: obj_multigrid
    use ICE_Mod_MPI,          only: mpi_size_, mpi_is_root
    use ICE_Mod_Metrics,      only: meshType
    implicit none
    type(ICE_domain_type), intent(inout), target :: grid
    character(len=:), allocatable :: fcut, fbc, line, section
    character(len=16) :: key
    integer(I4) :: u, ios, nline, ver, n, nc, c, f, p, r, q, g, ng, b, d, i, j, k, e, m, nb, ncell, nd, nret_d
    integer(I4) :: ia(9), idx(3), lo(3), hi(3), t(2), cell(4)
    integer(I4), allocatable :: cl_c(:,:), cl_cls(:), cl_grp(:), cut_no(:), order(:), gfirst(:), rdone(:)
    real(R8),    allocatable :: cl_v(:), cl_x(:,:), fc_S(:,:)
    real(R8) :: ra(6), w, s(3), h, v
    logical  :: has, there
    type(map3_type), allocatable :: cmap(:), fmap(:,:)
    type(map2_type), allocatable :: rmap(:,:)

    fcut  = 'INPUT/'//trim(ICE_phase_prefix)//'cut.txt'
    fbc   = 'INPUT/'//trim(ICE_phase_prefix)//'bc.txt'
    nb    = grid%nb
    ncell = size(grid%bc)/ngroups

    has = .false.
    do n = 1, size(grid%bc)
      if (grid%bc(n)%type == 105 .or. grid%bc(n)%type == 106) has = .true.
    enddo
    inquire(file=fcut, exist=there)
    if (has .and. .not. there) call refuse(fbc//' holds cut-overlap records (105/106) but '//fcut//' is missing')
    if (there .and. .not. has) call refuse(fcut//' is present but '//fbc//' holds no cut-overlap record (105/106)')
    if (.not. has) return

    if (obj_multigrid%MGL > 1) call refuse('[ICE-Multigrid] levels = '//i2s(obj_multigrid%MGL)//' with cut-overlap '// &
      'boundaries (105/106): a cut-overlap mesh runs on one grid level (set levels = 1)')
    if (mpi_size_ > 1) call refuse('cut-overlap boundaries (105/106) run on one MPI rank, and this run has '// &
      i2s(mpi_size_)//' ranks')

    ! every family's copy of the BC file holds family 1's cut-overlap records (105/106) and no other, at the same
    ! records: the indexes of the cut file are built from family 1's
    do n = 1, ncell
      e = (n - 1)*ngroups + 1
      do p = 2, ngroups
        f = grid%bc(e + p - 1)%type
        if (f /= grid%bc(e)%type .and. (any(f == [105, 106]) .or. any(grid%bc(e)%type == [105, 106]))) &
          call refuse(fbc//' record '//i2s(grid%bc(e + p - 1)%nrec)//', of family '//i2s(p)//'''s copy, has code '// &
            i2s(f)//' where record '//i2s(grid%bc(e)%nrec)//', of family 1''s, has '//i2s(grid%bc(e)%type)// &
            ': every family''s copy holds the cut-overlap records (105/106) of family 1''s')
      enddo
    enddo

    allocate(grid%cut)
    allocate(cmap(nb), fmap(nb, 3), rmap(nb, 6))
    do b = 1, nb
      allocate(cmap(b)%at(grid%blk(b)%dim(1), grid%blk(b)%dim(2), grid%blk(b)%dim(3)), source=0)
    enddo

    open(newunit=u, file=fcut, status='old', action='read', iostat=ios)
    if (ios /= 0) call refuse(fcut//' cannot be opened')
    nline = 0

    ! ---- CUT <version>, then the comment line
    section = 'CUT'
    call next_line()
    read(line, *, iostat=ios) key, ver
    if (ios /= 0 .or. trim(key) /= 'CUT') call refuse(fcut//' line '//i2s(nline)//': the line is not CUT <version>')
    if (ver /= 1) call refuse(fcut//' line '//i2s(nline)//': format version '//i2s(ver)//', and this version reads CUT 1')
    call next_line()
    if (index(adjustl(line), '#') /= 1) call refuse(fcut//' line '//i2s(nline)//': the line is not the comment line, '// &
      'which starts with #')

    ! ---- PAIRS
    call header('PAIRS', n)
    grid%cut%npair = n
    allocate(grid%cut%pair(2, n), grid%cut%ratio(n))
    do p = 1, n
      call next_line()
      read(line, *, iostat=ios) ia(1:2), w, ia(3)
      call need('H G ratio n_coarser', [w])
      do e = 1, 2
        if (ia(e) < 1 .or. ia(e) > nb) call refuse(where_()//'the block '//i2s(ia(e))//' is not a block of the mesh')
      enddo
      if (ia(1) == ia(2)) call refuse(where_()//'the owner and the cut block are one block, '//i2s(ia(1)))
      grid%cut%pair(:, p) = ia(1:2)
      grid%cut%ratio(p)   = w
    enddo

    ! ---- CELLS
    call header('CELLS', nc)
    allocate(cl_c(4, nc), cl_cls(nc), cl_grp(nc), cut_no(nc), cl_v(nc), cl_x(3, nc), rdone(nc))
    cut_no = 0
    rdone  = 0
    do c = 1, nc
      call next_line()
      read(line, *, iostat=ios) ia(1:6), ra(1:4)
      call need('block i j k class group V_open xc yc zc', ra(1:4))
      if (.not. is_cell(ia(1:4))) call refuse(where_()//'the cell '//cell_txt(ia(1:4))//' is not a cell of the mesh')
      if (.not. any(grid%cut%pair(2, :) == ia(1))) call refuse(where_()//'the cell '//cell_txt(ia(1:4))//' is in '// &
        'block '//i2s(ia(1))//', the cut block of no pair of PAIRS')
      if (ia(5) < 0 .or. ia(5) > 2) call refuse(where_()//'the class of the cell '//cell_txt(ia(1:4))//' is '// &
        i2s(ia(5))//', not 0, 1 or 2')
      if (ia(6) < 0) call refuse(where_()//'the group of the cell '//cell_txt(ia(1:4))//' is negative')
      if (ia(5) == 0 .and. ia(6) == 0) call refuse(where_()//'the active cell '//cell_txt(ia(1:4))//' is in no group: '// &
        'an active cell is listed only as a member of a group')
      if (ia(5) == 2 .and. ia(6) /= 0) call refuse(where_()//'the retired cell '//cell_txt(ia(1:4))//' is in a group')
      if (cmap(ia(1))%at(ia(2), ia(3), ia(4)) /= 0) call refuse(where_()//'the cell '//cell_txt(ia(1:4))// &
        ' is listed twice')
      cmap(ia(1))%at(ia(2), ia(3), ia(4)) = c
      cl_c(:, c) = ia(1:4)
      cl_cls(c)  = ia(5)
      cl_grp(c)  = ia(6)
      cl_v(c)    = ra(1)
      cl_x(:, c) = ra(2:4)
    enddo
    call check_connections(.false.)
    grid%cut%ncut = count(cl_cls == 1)
    allocate(grid%cut%cut(4, grid%cut%ncut))
    q = 0
    do c = 1, nc
      if (cl_cls(c) /= 1) cycle
      q = q + 1
      cut_no(c) = q
      grid%cut%cut(:, q) = cl_c(:, c)
    enddo

    ! ---- FACES
    call header('FACES', n)
    grid%cut%nface = n
    allocate(grid%cut%face(5, n), grid%cut%face_x(3, n), fc_S(3, n))
    do f = 1, n
      call next_line()
      read(line, *, iostat=ios) ia(1:5), ra(1:6)
      call need('block d i j k Sx Sy Sz xf yf zf', ra(1:6))
      b = ia(1)
      d = ia(2)
      idx = ia(3:5)
      if (b < 1 .or. b > nb .or. d < 1 .or. d > 3) call refuse(where_()//'the face '//face_txt(ia(1:5))// &
        ' is not a face of the mesh')
      lo = 1
      lo(d) = 0
      hi = grid%blk(b)%dim
      if (any(idx < lo) .or. any(idx > hi)) call refuse(where_()//'the face '//face_txt(ia(1:5))// &
        ' is not a face of the mesh')
      if (.not. allocated(fmap(b, d)%at)) allocate(fmap(b, d)%at(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), source=0)
      if (fmap(b, d)%at(idx(1), idx(2), idx(3)) /= 0) call refuse(where_()//'the face '//face_txt(ia(1:5))// &
        ' is listed twice')
      cell = [b, idx]
      t(1) = class_at(cell)
      cell(d + 1) = cell(d + 1) + 1
      t(2) = class_at(cell)
      if (all(t == 0)) call refuse(where_()//'the face '//face_txt(ia(1:5))//' is a face of no cut or retired cell')
      fmap(b, d)%at(idx(1), idx(2), idx(3)) = f
      grid%cut%face(:, f)   = ia(1:5)
      fc_S(:, f)            = ra(1:3)
      grid%cut%face_x(:, f) = ra(4:6)
    enddo
    call check_connections(.true.)

    ! ---- PIECES. The 105 records, per block face, by the two indices of their cell along it (the entries of family 1:
    !      every family's copy holds the same cells)
    do n = 1, ncell
      e = (n - 1)*ngroups + 1
      if (grid%bc(e)%type /= 105) cycle
      b = grid%bc(e)%b
      f = grid%bc(e)%f
      if (.not. allocated(rmap(b, f)%at)) then
        t = tangential(f, grid%blk(b)%dim(1), grid%blk(b)%dim(2), grid%blk(b)%dim(3))
        allocate(rmap(b, f)%at(t(1), t(2)), source=0)
      endif
      t = tangential(f, grid%bc(e)%i, grid%bc(e)%j, grid%bc(e)%k)
      rmap(b, f)%at(t(1), t(2)) = n
    enddo
    call header('PIECES', n)
    grid%cut%npiece = n
    allocate(grid%cut%pc_h(5, n), grid%cut%pc_g(4, n), grid%cut%pc_S(3, n), grid%cut%pc_x(3, n))
    allocate(grid%cut%rec_first(ncell + 1), grid%cut%cell_first(grid%cut%ncut + 1), source=0)
    do p = 1, n
      call next_line()
      read(line, *, iostat=ios) ia(1:9), ra(1:6)
      call need('Hb Hi Hj Hk Hf Gb Gi Gj Gk Sx Sy Sz xp yp zp', ra(1:6))
      if (.not. is_cell(ia(1:4))) call refuse(where_()//'the owner cell '//cell_txt(ia(1:4))//' is not a cell of the mesh')
      if (.not. is_cell(ia(6:9))) call refuse(where_()//'the cut cell '//cell_txt(ia(6:9))//' is not a cell of the mesh')
      if (.not. is_pair(ia(1), ia(6))) call refuse(where_()//'the blocks '//i2s(ia(1))//' and '//i2s(ia(6))// &
        ' are not a pair of PAIRS, owner and cut block')
      q = record_of(ia(1:5))
      if (q == 0) call refuse(where_()//'the owner cell '//cell_txt(ia(1:4))//' holds no 105 record on its face '// &
        i2s(ia(5)))
      c = cmap(ia(6))%at(ia(7), ia(8), ia(9))
      if (c == 0) then
        call refuse(where_()//'the cell '//cell_txt(ia(6:9))//' of a piece is not a cut cell of CELLS')
      elseif (cl_cls(c) /= 1) then
        call refuse(where_()//'the cell '//cell_txt(ia(6:9))//' of a piece is not a cut cell of CELLS')
      endif
      grid%cut%pc_h(:, p) = ia(1:5)
      grid%cut%pc_g(:, p) = ia(6:9)
      grid%cut%pc_S(:, p) = ra(1:3)
      grid%cut%pc_x(:, p) = ra(4:6)
      grid%cut%rec_first(q) = grid%cut%rec_first(q) + 1
      grid%cut%cell_first(cut_no(c)) = grid%cut%cell_first(cut_no(c)) + 1
    enddo

    ! ---- RETIRED
    call header('RETIRED', n)
    grid%cut%nret = n
    allocate(grid%cut%ret(4, n), grid%cut%ret_first(n + 1), grid%cut%ret_d(4, 8*n), grid%cut%ret_w(8*n))
    grid%cut%ret_first(1) = 1
    do r = 1, n
      call next_line()
      read(line, *, iostat=ios) ia(1:5)
      call need('block i j k nd')
      cell = ia(1:4)
      if (.not. is_cell(cell)) call refuse(where_()//'the retired cell '//cell_txt(cell)//' is not a cell of the mesh')
      c = cmap(cell(1))%at(cell(2), cell(3), cell(4))
      if (c == 0) then
        call refuse(where_()//'the cell '//cell_txt(cell)//' is not a retired cell of CELLS')
      elseif (cl_cls(c) /= 2) then
        call refuse(where_()//'the cell '//cell_txt(cell)//' is not a retired cell of CELLS')
      endif
      if (rdone(c) /= 0) call refuse(where_()//'the retired cell '//cell_txt(cell)//' is listed twice')
      rdone(c) = 1
      nd = ia(5)
      if (nd < 1 .or. nd > 8) call refuse(where_()//'the retired cell '//cell_txt(cell)//' has '//i2s(nd)// &
        ' donors, not 1 to 8')
      grid%cut%ret(:, r) = cell
      grid%cut%ret_first(r + 1) = grid%cut%ret_first(r) + nd
      w = 0._R8
      do q = grid%cut%ret_first(r), grid%cut%ret_first(r + 1) - 1
        call next_line()
        read(line, *, iostat=ios) ia(1:4), ra(1)
        call need('Hb Hi Hj Hk weight', ra(1:1))
        if (.not. is_pair(ia(1), cell(1))) call refuse(where_()//'the donor block '//i2s(ia(1))//' of the retired '// &
          'cell '//cell_txt(cell)//' is not its owner block in PAIRS')
        if (.not. first_layer(ia(1:4))) call refuse(fcut//' RETIRED cell '//cell_txt(cell)//': donor '// &
          cell_txt(ia(1:4))//' is neither an interior cell of block '//i2s(ia(1))//' nor a ghost cell of its first '// &
          'layer across one face, the only ghost cells ICE fills')
        if (class_at(ia(1:4)) == 2) call refuse(where_()//'the donor '//cell_txt(ia(1:4))//' of the retired cell '// &
          cell_txt(cell)//' is a retired cell')
        call no_chained(ia(1:4), where_()//'the donor '//cell_txt(ia(1:4))//' of the retired cell '//cell_txt(cell))
        if (.not. (ra(1) >= 0._R8 .and. ra(1) <= 1._R8)) call refuse(where_()//'a weight of the retired cell '// &
          cell_txt(cell)//' is '//r2s(ra(1))//', not in [0, 1]')
        grid%cut%ret_d(:, q) = ia(1:4)
        grid%cut%ret_w(q)    = ra(1)
        w = w + ra(1)
      enddo
      if (.not. abs(w - 1._R8) <= weight_tol) call refuse(where_()//'the weights of the retired cell '// &
        cell_txt(cell)//' sum to 1 + '//r2s(w - 1._R8)//', not to 1 within 1e-12')
    enddo
    close(u)
    nret_d = grid%cut%ret_first(n + 1) - 1
    grid%cut%ret_d = grid%cut%ret_d(:, 1:nret_d)
    grid%cut%ret_w = grid%cut%ret_w(1:nret_d)
    do c = 1, nc
      if (cl_cls(c) == 2 .and. rdone(c) == 0) call refuse(fcut//': the retired cell '//cell_txt(cl_c(:, c))// &
        ' has no line in RETIRED')
    enddo

    ! ---- every face between a retired cell and an active or cut cell of its block: listed, closed (on a 2-D mesh not
    !      the faces along k, which the writer never lists)
    do c = 1, nc
      if (cl_cls(c) /= 2) cycle
      do d = 1, 3
        if (d == 3 .and. meshType /= 3) cycle
        do e = 0, 1
          cell = cl_c(:, c)
          cell(d + 1) = cell(d + 1) + 2*e - 1
          if (.not. is_cell(cell)) cycle
          if (class_at(cell) == 2) cycle
          idx = cl_c(2:4, c)
          idx(d) = idx(d) - 1 + e
          f = 0
          if (allocated(fmap(cell(1), d)%at)) f = fmap(cell(1), d)%at(idx(1), idx(2), idx(3))
          if (f == 0) then
            call refuse(fcut//': the face '//face_txt([cell(1), d, idx])//' between the retired cell '// &
              cell_txt(cl_c(:, c))//' and the cell '//cell_txt(cell)//' is not listed: a face between a retired '// &
              'cell and an active or cut one is listed, closed')
          elseif (any(fc_S(:, f) /= 0._R8)) then
            call refuse(fcut//': the face '//face_txt([cell(1), d, idx])//' between the retired cell '// &
              cell_txt(cl_c(:, c))//' and the cell '//cell_txt(cell)//' is listed open: a face between a retired '// &
              'cell and an active or cut one is listed, closed')
          endif
        enddo
      enddo
    enddo

    ! ---- the groups: two face neighbours of one block, one a cut cell below one half of its volume open, the other
    !      at or above it within merge_band; the holder is the member of lower (k, j, i)
    allocate(order(nc))
    m = 0
    do c = 1, nc
      if (cl_grp(c) == 0) cycle
      m = m + 1
      order(m) = c
    enddo
    call sort_by_key(cl_grp, order(1:m))
    allocate(gfirst(m + 1))
    ng = 0
    do q = 1, m
      if (q > 1) then
        if (cl_grp(order(q)) == cl_grp(order(q - 1))) cycle
      endif
      ng = ng + 1
      gfirst(ng) = q
    enddo
    gfirst(ng + 1) = m + 1
    grid%cut%ngroup = ng
    allocate(grid%cut%grp_hold(4, ng), grid%cut%grp_mate(4, ng), grid%cut%grp_vol(ng))
    do g = 1, ng
      call check_group(g)
    enddo

    ! ---- every active member of a group: the volume of its cell. Every cut cell: in a group or not below one half of
    !      its volume open (by more than merge_band), its open volume in (0, V], and its closure; the pieces of each cut
    !      cell and of each 105 record, in the order of the file
    do c = 1, nc
      v = grid%blk(cl_c(1, c))%vol(cl_c(2, c), cl_c(3, c), cl_c(4, c))
      if (cl_cls(c) == 0 .and. .not. abs(cl_v(c)/v - 1._R8) <= volume_tol) call refuse(fcut//': active cell '// &
        cell_txt(cl_c(:, c))//' of group '//i2s(cl_grp(c))//': volume '//r2s(cl_v(c))//', not the volume of the '// &
        'cell, '//r2s(v)//', by '//r2s(cl_v(c)/v - 1._R8)//' of it, more than 1e-9')
      if (cl_cls(c) /= 1) cycle
      if (.not. cl_v(c) > 0._R8) call refuse(fcut//': cut cell '//cell_txt(cl_c(:, c))//': open volume '// &
        r2s(cl_v(c))//', not positive')
      if (.not. cl_v(c) <= v*(1._R8 + volume_tol)) call refuse(fcut//': cut cell '//cell_txt(cl_c(:, c))// &
        ': open volume '//r2s(cl_v(c))//' above the volume of the cell, '//r2s(v)//', by '//r2s(cl_v(c)/v - 1._R8)// &
        ' of it, more than 1e-9')
      if (cl_grp(c) == 0 .and. cl_v(c)/v < 0.5_R8 - merge_band) call refuse(fcut//': cut cell '//cell_txt(cl_c(:, c))// &
        ' has open fraction '//f2s(cl_v(c)/v)//', below 0.5, and no group')
    enddo
    call to_starts(grid%cut%cell_first)
    call to_starts(grid%cut%rec_first)
    allocate(grid%cut%cell_pc(grid%cut%npiece), grid%cut%rec_pc(grid%cut%npiece))
    do p = 1, grid%cut%npiece
      q = cut_no(cmap(grid%cut%pc_g(1, p))%at(grid%cut%pc_g(2, p), grid%cut%pc_g(3, p), grid%cut%pc_g(4, p)))
      grid%cut%cell_pc(grid%cut%cell_first(q)) = p
      grid%cut%cell_first(q) = grid%cut%cell_first(q) + 1
      q = record_of(grid%cut%pc_h(:, p))
      grid%cut%rec_pc(grid%cut%rec_first(q)) = p
      grid%cut%rec_first(q) = grid%cut%rec_first(q) + 1
    enddo
    call to_starts_back(grid%cut%cell_first)
    call to_starts_back(grid%cut%rec_first)
    do q = 1, grid%cut%ncut
      cell = grid%cut%cut(:, q)
      s = 0._R8
      do d = 1, 3
        idx = cell(2:4)
        s = s + face_S(cell(1), d, idx)
        idx(d) = idx(d) - 1
        s = s - face_S(cell(1), d, idx)
      enddo
      do p = grid%cut%cell_first(q), grid%cut%cell_first(q + 1) - 1
        s = s - grid%cut%pc_S(:, grid%cut%cell_pc(p))
      enddo
      h = cell_size(cell)
      if (.not. norm2(s) <= closure_tol*h**2) call refuse(fcut//': cut cell '//cell_txt(cell)//' does not close: '// &
        '|open faces - pieces| = '//r2s(norm2(s)/h**2)//' h^2 > 1e-9 h^2')
    enddo

    ! ---- stored on the blocks: classes, groups, positions
    do b = 1, nb
      i = grid%blk(b)%dim(1) ; j = grid%blk(b)%dim(2) ; k = grid%blk(b)%dim(3)
      allocate(grid%blk(b)%cut_cls(i, j, k), source=0)
      allocate(grid%blk(b)%cut_hold(3, i, j, k), grid%blk(b)%cut_mate(3, i, j, k), source=0)
      allocate(grid%blk(b)%cut_x(3, 0:i+1, 0:j+1, 0:k+1), source=ieee_value(1._R8, ieee_quiet_nan))
      do k = 1, grid%blk(b)%dim(3) ; do j = 1, grid%blk(b)%dim(2) ; do i = 1, grid%blk(b)%dim(1)
        grid%blk(b)%cut_hold(:, i, j, k) = [i, j, k]
      enddo ; enddo ; enddo
    enddo
    do c = 1, nc
      b = cl_c(1, c) ; i = cl_c(2, c) ; j = cl_c(3, c) ; k = cl_c(4, c)
      grid%blk(b)%cut_cls(i, j, k) = cl_cls(c)
      if (cl_cls(c) == 2) grid%blk(b)%cut_hold(:, i, j, k) = 0
      if (cl_cls(c) /= 0) grid%blk(b)%cut_x(:, i, j, k) = cl_x(:, c)
    enddo
    do g = 1, ng
      b = grid%cut%grp_hold(1, g)
      associate (hh => grid%cut%grp_hold(2:4, g), mm => grid%cut%grp_mate(2:4, g))
        c = cmap(b)%at(hh(1), hh(2), hh(3))
        q = cmap(b)%at(mm(1), mm(2), mm(3))
        s = (cl_v(c)*cl_x(:, c) + cl_v(q)*cl_x(:, q))/(cl_v(c) + cl_v(q))
        grid%blk(b)%cut_hold(:, mm(1), mm(2), mm(3)) = hh
        grid%blk(b)%cut_mate(:, hh(1), hh(2), hh(3)) = mm
        grid%blk(b)%cut_mate(:, mm(1), mm(2), mm(3)) = hh
        grid%blk(b)%cut_x(:, hh(1), hh(2), hh(3)) = s
        grid%blk(b)%cut_x(:, mm(1), mm(2), mm(3)) = s
      end associate
    enddo

    ! ---- the donors of the 105 and 106 records
    do n = 1, size(grid%bc)
      if (grid%bc(n)%type == 105 .or. grid%bc(n)%type == 106) call check_record(n)
    enddo

    ! ---- the open volumes and faces replace the whole ones
    do c = 1, nc
      if (cl_cls(c) == 1) grid%blk(cl_c(1, c))%vol(cl_c(2, c), cl_c(3, c), cl_c(4, c)) = cl_v(c)
    enddo
    do b = 1, nb
      grid%blk(b)%cut_vgrp = grid%blk(b)%vol
    enddo
    ! a group's volume: the sum of its members' volumes as ICE holds them (the open one of a cut member, the mesh's of
    ! an active one, which the file gives within 1e-9), so that every weighting by vol over it is exact
    do g = 1, ng
      b = grid%cut%grp_hold(1, g)
      grid%cut%grp_vol(g) = grid%blk(b)%vol(grid%cut%grp_hold(2, g), grid%cut%grp_hold(3, g), grid%cut%grp_hold(4, g)) &
                          + grid%blk(b)%vol(grid%cut%grp_mate(2, g), grid%cut%grp_mate(3, g), grid%cut%grp_mate(4, g))
      grid%blk(b)%cut_vgrp(grid%cut%grp_hold(2, g), grid%cut%grp_hold(3, g), grid%cut%grp_hold(4, g)) = grid%cut%grp_vol(g)
      grid%blk(b)%cut_vgrp(grid%cut%grp_mate(2, g), grid%cut%grp_mate(3, g), grid%cut%grp_mate(4, g)) = grid%cut%grp_vol(g)
    enddo
    do f = 1, grid%cut%nface
      b = grid%cut%face(1, f) ; d = grid%cut%face(2, f)
      i = grid%cut%face(3, f) ; j = grid%cut%face(4, f) ; k = grid%cut%face(5, f)
      w = norm2(fc_S(:, f))
      grid%blk(b)%dir(d)%f(i, j, k)%A = w
      if (w > 0._R8) grid%blk(b)%dir(d)%f(i, j, k)%N = fc_S(:, f)/w
    enddo

    call build_lists()

    if (mpi_is_root) write(*,'(A,5(I0,A))') ' Cut-overlap, '//fcut//': ', grid%cut%ncut, ' cut cells, ', ng, &
      ' groups, ', grid%cut%nret, ' retired cells, ', grid%cut%npiece, ' pieces, ', grid%cut%nface, ' faces listed'

  contains

    !> The next line of the file that is not blank, whole, into line; the end of the file inside a section stops
    subroutine next_line()
      character(len=256) :: piece
      integer(I4) :: nread
      do
        line = ''
        do
          read(u, '(A)', advance='no', iostat=ios, size=nread) piece
          line = line//piece(1:nread)
          if (ios /= 0) exit
        enddo
        if (is_iostat_eor(ios)) ios = 0
        if (is_iostat_end(ios) .and. len(line) > 0) ios = 0
        if (ios /= 0) call refuse(fcut//' ends at line '//i2s(nline)//', inside '//section)
        nline = nline + 1
        if (len_trim(line) > 0) exit
      enddo
    end subroutine next_line

    !> The header line of a section, <name> <count>
    subroutine header(name, count)
      character(len=*), intent(in)  :: name
      integer(I4),      intent(out) :: count
      section = name
      call next_line()
      read(line, *, iostat=ios) key, count
      if (ios /= 0 .or. trim(key) /= name) call refuse(fcut//' line '//i2s(nline)//': the line is not '//name// &
        ' <count>')
      if (count < 0) call refuse(fcut//' line '//i2s(nline)//': the count of '//name//' is negative')
    end subroutine header

    !> The line just read was read whole (ios of its list-directed read; too few values give ios < 0) and its reals
    !> are finite
    subroutine need(fields, reals)
      character(len=*),   intent(in) :: fields
      real(R8), optional, intent(in) :: reals(:)
      if (ios /= 0) call refuse(where_()//'the line is not '//fields//': "'//trim(line(1:min(len(line), 200)))//'"')
      if (present(reals)) then
        if (.not. all(ieee_is_finite(reals))) call refuse(where_()//'a value is not finite: "'// &
          trim(line(1:min(len(line), 200)))//'"')
      endif
    end subroutine need

    !> "<file> line L (<SECTION>): "
    function where_() result(txt)
      character(len=:), allocatable :: txt
      txt = fcut//' line '//i2s(nline)//' ('//section//'): '
    end function where_

    logical function is_cell(c4)
      integer(I4), intent(in) :: c4(4)
      is_cell = c4(1) >= 1 .and. c4(1) <= nb
      if (is_cell) is_cell = all(c4(2:4) >= 1 .and. c4(2:4) <= grid%blk(c4(1))%dim)
    end function is_cell

    !> A cell of block c4(1), or a ghost cell of its first layer across one face (one index 0 or N + 1)
    logical function first_layer(c4)
      integer(I4), intent(in) :: c4(4)
      first_layer = c4(1) >= 1 .and. c4(1) <= nb
      if (first_layer) first_layer = all(c4(2:4) >= 0 .and. c4(2:4) <= grid%blk(c4(1))%dim + 1) .and. &
                                     count(c4(2:4) < 1 .or. c4(2:4) > grid%blk(c4(1))%dim) <= 1
    end function first_layer

    !> The class CELLS gives the cell c4 of the mesh: 0 for a cell it does not list and for one off its block
    integer function class_at(c4)
      integer(I4), intent(in) :: c4(4)
      integer(I4) :: cc
      class_at = 0
      if (.not. is_cell(c4)) return
      cc = cmap(c4(1))%at(c4(2), c4(3), c4(4))
      if (cc > 0) class_at = cl_cls(cc)
    end function class_at

    !> A donor ghost cell c4 holds what the record of the cell across its face writes. When that cell is cut or retired
    !> (its block the cut block of another pair: chained pairs), the record can write the ghost after the 106 records
    !> and the retired cells have read it: refused, as the mesh tool refuses it
    subroutine no_chained(c4, who)
      integer(I4),      intent(in) :: c4(4)
      character(len=*), intent(in) :: who
      integer(I4) :: nc4(4)
      if (is_cell(c4)) return
      nc4 = [c4(1), min(max(c4(2:4), 1), grid%blk(c4(1))%dim)]
      if (class_at(nc4) /= 0) call refuse(who//' is a ghost cell of the cut or retired cell '//cell_txt(nc4)// &
        ': a donor beside the cut region of another pair (chained pairs) is not read in this version')
    end subroutine no_chained

    !> Whether blocks hb and gb are the owner and the cut block of a pair
    logical function is_pair(hb, gb)
      integer(I4), intent(in) :: hb, gb
      is_pair = any(grid%cut%pair(1, :) == hb .and. grid%cut%pair(2, :) == gb)
    end function is_pair

    !> The boundary cell n of grid%bc whose 105 record is (b, i, j, k, f); 0 if there is none
    integer function record_of(h5)
      integer(I4), intent(in) :: h5(5)
      integer(I4) :: tt(2), ee
      record_of = 0
      if (h5(5) < 1 .or. h5(5) > 6) return
      if (.not. allocated(rmap(h5(1), h5(5))%at)) return
      tt = tangential(h5(5), h5(2), h5(3), h5(4))
      if (any(tt < 1) .or. any(tt > shape(rmap(h5(1), h5(5))%at))) return
      record_of = rmap(h5(1), h5(5))%at(tt(1), tt(2))
      if (record_of == 0) return
      ee = (record_of - 1)*ngroups + 1
      if (any([grid%bc(ee)%i, grid%bc(ee)%j, grid%bc(ee)%k] /= h5(2:4))) record_of = 0
    end function record_of

    !> Group gg, the lines order(gfirst(gg):gfirst(gg+1)-1) of CELLS: a pair as the file must give it; then its holder
    !> and its other member
    subroutine check_group(gg)
      integer(I4), intent(in) :: gg
      integer(I4) :: a1, a2
      real(R8)    :: fr(2)
      logical     :: ok
      a1 = 0
      a2 = 0
      ok = gfirst(gg + 1) - gfirst(gg) == 2
      if (ok) then
        a1 = order(gfirst(gg))
        a2 = order(gfirst(gg) + 1)
        ok = cl_c(1, a1) == cl_c(1, a2) .and. sum(abs(cl_c(2:4, a1) - cl_c(2:4, a2))) == 1
      endif
      if (ok) then
        fr(1) = fraction_of(a1)
        fr(2) = fraction_of(a2)
        ok = (cl_cls(a1) == 1 .and. fr(1) < 0.5_R8 .and. fr(2) >= 0.5_R8 - merge_band) .or. &
             (cl_cls(a2) == 1 .and. fr(2) < 0.5_R8 .and. fr(1) >= 0.5_R8 - merge_band)
      endif
      if (.not. ok) call refuse(fcut//': group '//i2s(cl_grp(order(gfirst(gg))))//' is not two face neighbours with '// &
        'one small cut cell')
      if (later(cl_c(2:4, a1), cl_c(2:4, a2))) then
        grid%cut%grp_hold(:, gg) = cl_c(:, a2)
        grid%cut%grp_mate(:, gg) = cl_c(:, a1)
      else
        grid%cut%grp_hold(:, gg) = cl_c(:, a1)
        grid%cut%grp_mate(:, gg) = cl_c(:, a2)
      endif
    end subroutine check_group

    !> The open fraction of the cell of line cc of CELLS: of the file over ICE's volume for a cut cell, 1 otherwise
    real(R8) function fraction_of(cc)
      integer(I4), intent(in) :: cc
      fraction_of = 1._R8
      if (cl_cls(cc) == 1) fraction_of = cl_v(cc)/grid%blk(cl_c(1, cc))%vol(cl_c(2, cc), cl_c(3, cc), cl_c(4, cc))
    end function fraction_of

    !> The area vector, along +d, of the face of direction dd at index fi of block bb: the open one of the file where
    !> it lists the face, the mesh's whole one otherwise
    function face_S(bb, dd, fi) result(sv)
      integer(I4), intent(in) :: bb, dd, fi(3)
      real(R8) :: sv(3)
      integer(I4) :: ff
      ff = 0
      if (allocated(fmap(bb, dd)%at)) ff = fmap(bb, dd)%at(fi(1), fi(2), fi(3))
      if (ff > 0) then
        sv = fc_S(:, ff)
      else
        sv = grid%blk(bb)%dir(dd)%f(fi(1), fi(2), fi(3))%A*grid%blk(bb)%dir(dd)%f(fi(1), fi(2), fi(3))%N
      endif
    end function face_S

    !> The size of a cell for its closure, ATLAS's: the cube root of its volume on a 3-D mesh; on a 2-D one sqrt(V / t),
    !> t the mean length of its four k edges
    real(R8) function cell_size(c4)
      integer(I4), intent(in) :: c4(4)
      integer(I4) :: a, bb
      real(R8)    :: tk
      if (meshType == 3) then
        cell_size = grid%blk(c4(1))%vol(c4(2), c4(3), c4(4))**(1._R8/3._R8)
      else
        tk = 0._R8
        do bb = 0, 1 ; do a = 0, 1
          tk = tk + norm2(grid%blk(c4(1))%node(c4(2)-1+a, c4(3)-1+bb, c4(4))%c - &
                          grid%blk(c4(1))%node(c4(2)-1+a, c4(3)-1+bb, c4(4)-1)%c)
        enddo ; enddo
        cell_size = sqrt(grid%blk(c4(1))%vol(c4(2), c4(3), c4(4))/(tk/4._R8))
      endif
    end function cell_size

    !> The donors of the cut-overlap record nn of grid%bc. 105, a face of an owner block H inside its cut block G: cells
    !> of G, not retired, a group's holder for the group, weights > 0. 106, a face of G inside H: cells of H or ghost
    !> cells of H's first layer across one face, at most 8 per layer, weights in [0, 1]. Per ghost layer at least one
    !> donor, the weights summing to 1.
    subroutine check_record(nn)
      integer(I4), intent(in) :: nn
      integer(I4) :: code, lay, s1, s2, ss, dc(4)
      real(R8)    :: ws, wd
      character(len=:), allocatable :: rec
      code = grid%bc(nn)%type
      rec = fbc//' record '//i2s(grid%bc(nn)%nrec)//' (code '//i2s(code)//'): '
      if (code == 105 .and. .not. any(grid%cut%pair(1, :) == grid%bc(nn)%b)) call refuse(rec//'block '// &
        i2s(grid%bc(nn)%b)//' is the owner block of no pair of '//fcut)
      if (code == 106 .and. .not. any(grid%cut%pair(2, :) == grid%bc(nn)%b)) call refuse(rec//'block '// &
        i2s(grid%bc(nn)%b)//' is the cut block of no pair of '//fcut)
      if (code == 106) then
        dc = [grid%bc(nn)%b, grid%bc(nn)%i, grid%bc(nn)%j, grid%bc(nn)%k]
        if (class_at(dc) == 0) call refuse(rec//'its cell '//cell_txt(dc)//' is neither cut nor retired: a face '// &
          'inside the owner is a face of a cut or a retired cell')
      endif
      do lay = 1, 2
        if (lay == 1) then
          s1 = 1
          s2 = grid%bc(nn)%ni(1)
        else
          s1 = grid%bc(nn)%ni(1) + 1
          s2 = sum(grid%bc(nn)%ni)
        endif
        if (grid%bc(nn)%ni(lay) < 1 .or. (code == 106 .and. grid%bc(nn)%ni(lay) > 8)) call refuse(rec// &
          'ghost layer '//i2s(lay)//' has '//i2s(grid%bc(nn)%ni(lay))//' donors')
        ws = 0._R8
        do ss = s1, s2
          dc = grid%bc(nn)%donorID(ss, 1:4)
          wd = grid%bc(nn)%volume_fraction(ss)
          ws = ws + wd
          if (code == 105) then
            if (.not. is_pair(grid%bc(nn)%b, dc(1)) .or. .not. is_cell(dc)) call refuse(rec//'donor '//cell_txt(dc)// &
              ' is not a cell of the cut block of a pair whose owner is block '//i2s(grid%bc(nn)%b))
            if (grid%blk(dc(1))%cut_cls(dc(2), dc(3), dc(4)) == 2 .or. &
                any(grid%blk(dc(1))%cut_hold(:, dc(2), dc(3), dc(4)) /= dc(2:4))) call refuse(rec//'donor '// &
              cell_txt(dc)//' is a retired cell, or a group member that is not its holder')
            if (.not. wd > 0._R8) call refuse(rec//'the weight of donor '//cell_txt(dc)//' is '//r2s(wd)// &
              ', not positive')
          else
            if (.not. is_pair(dc(1), grid%bc(nn)%b)) call refuse(rec//'donor '//cell_txt(dc)//' is not a cell of the '// &
              'owner block of block '//i2s(grid%bc(nn)%b))
            if (.not. first_layer(dc)) call refuse(rec//'donor '//cell_txt(dc)//' is neither an interior cell of '// &
              'block '//i2s(dc(1))//' nor a ghost cell of its first layer across one face, the only ghost cells ICE fills')
            if (class_at(dc) == 2) call refuse(rec//'donor '//cell_txt(dc)//' is a retired cell')
            call no_chained(dc, rec//'donor '//cell_txt(dc))
            if (.not. (wd >= 0._R8 .and. wd <= 1._R8)) call refuse(rec//'the weight of donor '//cell_txt(dc)//' is '// &
              r2s(wd)//', not in [0, 1]')
          endif
        enddo
        if (.not. abs(ws - 1._R8) <= weight_tol) call refuse(rec//'the weights of ghost layer '//i2s(lay)// &
          ' sum to 1 + '//r2s(ws - 1._R8)//', not to 1 within 1e-12')
      enddo
    end subroutine check_record

    !> The connection and periodic records (101, 201): no cell of its two sides retired (the cut region of a cut block
    !> may not reach a connection or periodic face of that block in this version: between a retired cell and one that
    !> is not, the flux of the face, computed once for its two cells, would be half lost, and nothing checks what the
    !> ghosts of a record joining two retired cells would read); with faces, no face of a side listed in FACES (a
    !> connection takes whole faces: the open areas of its two sides could differ)
    subroutine check_connections(faces)
      logical, intent(in) :: faces
      integer(I4) :: nn, sd, cs(4, 2), fs(2), dd, fi(3)
      logical     :: rt(2)
      character(len=:), allocatable :: rec, why
      do nn = 1, size(grid%bc)
        if (grid%bc(nn)%type /= 101 .and. grid%bc(nn)%type /= 201) cycle
        rec = fbc//' record '//i2s(grid%bc(nn)%nrec)//' (code '//i2s(grid%bc(nn)%type)//')'
        cs(:, 1) = [grid%bc(nn)%b, grid%bc(nn)%i, grid%bc(nn)%j, grid%bc(nn)%k]
        cs(:, 2) = [grid%bc(nn)%bs, grid%bc(nn)%is, grid%bc(nn)%js, grid%bc(nn)%ks]
        fs = [grid%bc(nn)%f, grid%bc(nn)%fs]
        if (.not. faces) then
          rt = [class_at(cs(:, 1)) == 2, class_at(cs(:, 2)) == 2]
          why = ': the cut region of a cut block may not reach a connection or periodic face of that block in this version'
          if (all(rt)) then
            call refuse(rec//' joins the retired cells '//cell_txt(cs(:, 1))//' and '//cell_txt(cs(:, 2))//why)
          elseif (any(rt)) then
            sd = merge(1, 2, rt(1))
            call refuse(rec//' joins the retired cell '//cell_txt(cs(:, sd))//' to the cell '//cell_txt(cs(:, 3 - sd))// &
              why)
          endif
          cycle
        endif
        do sd = 1, 2
          dd = (fs(sd) + 1)/2
          fi = cs(2:4, sd)
          if (mod(fs(sd), 2) == 1) fi(dd) = fi(dd) - 1
          if (.not. allocated(fmap(cs(1, sd), dd)%at)) cycle
          if (fmap(cs(1, sd), dd)%at(fi(1), fi(2), fi(3)) /= 0) call refuse(rec//': face '//i2s(fs(sd))// &
            ' of the cell '//cell_txt(cs(:, sd))//', which '//fcut//' lists (FACES): a connection takes whole faces')
        enddo
      enddo
    end subroutine check_connections

    !> The lists the scheme walks: the units that step as one (groups, then lone cut cells), the 106 records, the
    !> records on a retired cell, whose first ghost reads it (a connection on one is refused, a chimera record never
    !> stands beside a cut), and the pieces' flux array
    subroutine build_lists()
      integer(I4) :: u, nn, nlone, s1(4)
      logical     :: lone, reads
      nlone = 0
      do q = 1, grid%cut%ncut
        cell = grid%cut%cut(:, q)
        if (all(grid%blk(cell(1))%cut_mate(:, cell(2), cell(3), cell(4)) == 0)) nlone = nlone + 1
      enddo
      grid%cut%nunit = ng + nlone
      allocate(grid%cut%unit_n(grid%cut%nunit), grid%cut%unit_c(4, 2, grid%cut%nunit), &
               grid%cut%unit_q(2, grid%cut%nunit), source=0)
      allocate(grid%cut%unit_v(grid%cut%nunit), source=0._R8)
      do g = 1, ng
        grid%cut%unit_n(g) = 2
        grid%cut%unit_c(:, 1, g) = grid%cut%grp_hold(:, g)
        grid%cut%unit_c(:, 2, g) = grid%cut%grp_mate(:, g)
        grid%cut%unit_v(g) = grid%cut%grp_vol(g)
        do e = 1, 2
          c = cmap(grid%cut%unit_c(1, e, g))%at(grid%cut%unit_c(2, e, g), grid%cut%unit_c(3, e, g), &
                                                grid%cut%unit_c(4, e, g))
          grid%cut%unit_q(e, g) = cut_no(c)
        enddo
      enddo
      u = ng
      do q = 1, grid%cut%ncut
        cell = grid%cut%cut(:, q)
        lone = all(grid%blk(cell(1))%cut_mate(:, cell(2), cell(3), cell(4)) == 0)
        if (.not. lone) cycle
        u = u + 1
        grid%cut%unit_n(u) = 1
        grid%cut%unit_c(:, 1, u) = cell
        grid%cut%unit_q(1, u) = q
        grid%cut%unit_v(u) = grid%blk(cell(1))%vol(cell(2), cell(3), cell(4))
      enddo

      nn = count(grid%bc(:)%type == 106)
      allocate(grid%cut%post106(nn))
      nn = 0
      do n = 1, size(grid%bc)
        if (grid%bc(n)%type /= 106) cycle
        nn = nn + 1
        grid%cut%post106(nn) = n
      enddo
      allocate(grid%cut%refill(size(grid%bc)))
      nn = 0
      do n = 1, size(grid%bc)
        select case (grid%bc(n)%type)
        case (101, 102, 105, 106, 201)
          cycle
        case default
          s1 = [grid%bc(n)%b, grid%bc(n)%i, grid%bc(n)%j, grid%bc(n)%k]
          reads = retired(s1)
        end select
        if (.not. reads) cycle
        nn = nn + 1
        grid%cut%refill(nn) = n
      enddo
      grid%cut%refill = grid%cut%refill(1:nn)
      allocate(grid%cut%pc_F(ncond_max, grid%cut%npiece), source=0._R8)
    end subroutine build_lists

    !> Whether cell c4 (b, i, j, k) of the mesh is a retired cell
    logical function retired(c4)
      integer(I4), intent(in) :: c4(4)
      retired = .false.
      if (.not. is_cell(c4)) return
      retired = grid%blk(c4(1))%cut_cls(c4(2), c4(3), c4(4)) == 2
    end function retired

    subroutine refuse(text)
      character(len=*), intent(in) :: text
      if (mpi_is_root) write(*,'(A)') '[ERROR] ICE: '//text
      error stop 1
    end subroutine refuse

  end subroutine Setup_Cut


  !> Counts per entry (the last entry 0) to the first positions of a compressed list
  pure subroutine to_starts(first)
    integer(I4), intent(inout) :: first(:)
    integer(I4) :: ii, run, cnt
    run = 1
    do ii = 1, size(first)
      cnt = first(ii)
      first(ii) = run
      run = run + cnt
    enddo
  end subroutine to_starts

  !> After a fill that advanced every entry's first position past its items: the first positions again
  pure subroutine to_starts_back(first)
    integer(I4), intent(inout) :: first(:)
    integer(I4) :: ii
    do ii = size(first), 2, -1
      first(ii) = first(ii - 1)
    enddo
    first(1) = 1
  end subroutine to_starts_back

  !> Whether (i, j, k) a comes after b in (k, j, i) order
  pure logical function later(a, b)
    integer(I4), intent(in) :: a(3), b(3)
    integer(I4) :: m
    later = .false.
    do m = 3, 1, -1
      if (a(m) /= b(m)) then
        later = a(m) > b(m)
        return
      endif
    enddo
  end function later

  !> The two indices of a cell (or the two dimensions of a block) along face f
  pure function tangential(f, i, j, k) result(t)
    integer(I4), intent(in) :: f, i, j, k
    integer(I4) :: t(2)
    select case (f)
      case (1:2)    ; t = [j, k]
      case (3:4)    ; t = [i, k]
      case default  ; t = [i, j]
    end select
  end function tangential

  !> Sort idx by key(idx), entries of one key in their order (a heap sort on the pair)
  subroutine sort_by_key(key, idx)
    integer(I4), intent(in)    :: key(:)
    integer(I4), intent(inout) :: idx(:)
    integer(I4) :: n, i, last, t
    n = size(idx)
    do i = n/2, 1, -1
      call sift(i, n)
    enddo
    do last = n, 2, -1
      t = idx(1)
      idx(1) = idx(last)
      idx(last) = t
      call sift(1, last - 1)
    enddo
  contains
    logical function before(a, b)
      integer(I4), intent(in) :: a, b
      before = key(a) < key(b) .or. (key(a) == key(b) .and. a < b)
    end function before
    subroutine sift(first, last)
      integer(I4), intent(in) :: first, last
      integer(I4) :: root, child, tt
      root = first
      do while (2*root <= last)
        child = 2*root
        if (child < last) then
          if (before(idx(child), idx(child + 1))) child = child + 1
        endif
        if (.not. before(idx(root), idx(child))) return
        tt = idx(root)
        idx(root) = idx(child)
        idx(child) = tt
        root = child
      enddo
    end subroutine sift
  end subroutine sort_by_key

  pure function i2s(n) result(s)
    integer(I4), intent(in) :: n
    character(len=:), allocatable :: s
    character(len=16) :: buf
    write(buf, '(I0)') n
    s = trim(buf)
  end function i2s

  pure function r2s(x) result(s)
    real(R8), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: buf
    write(buf, '(ES10.3)') x
    s = trim(adjustl(buf))
  end function r2s

  !> An open fraction, to the digits that tell it from one half within the merge band
  pure function f2s(x) result(s)
    real(R8), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: buf
    write(buf, '(F12.10)') x
    s = trim(adjustl(buf))
  end function f2s

  !> "(block b, cell i j k)"
  pure function cell_txt(c4) result(s)
    integer(I4), intent(in) :: c4(4)
    character(len=:), allocatable :: s
    s = '(block '//i2s(c4(1))//', cell '//i2s(c4(2))//' '//i2s(c4(3))//' '//i2s(c4(4))//')'
  end function cell_txt

  !> "(block b, cell i j k, direction d)" of a FACES line b d i j k
  pure function face_txt(c5) result(s)
    integer(I4), intent(in) :: c5(5)
    character(len=:), allocatable :: s
    s = '(block '//i2s(c5(1))//', cell '//i2s(c5(3))//' '//i2s(c5(4))//' '//i2s(c5(5))//', direction '//i2s(c5(2))//')'
  end function face_txt

end module ICE_IO_Cut

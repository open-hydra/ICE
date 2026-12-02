!> Unit test of the cut-file reader (ICE_IO_Cut's Setup_Cut) on the stored pairs of test/Cut, which make_pairs.py writes
!> in closed form as ATLAS's BCB writes them (G, the cut block, block 1; H, the owner, block 2). Each pair is read
!> through Setup_BC and Setup_Cut on its mesh (setup_metrics on the nodes of its unit/mesh.txt), and what is stored is
!> held against its unit/expect.txt, which the generator writes in another layout than the cut file's:
!>   S1 the classes, the holders and other members of the groups, the group volumes (the sum of the members' volumes
!>      as ICE holds them, bit for bit, the file's within 1e-9 of it); the open volume of every cut cell in place of its
!>      volume, every other volume as it was
!>   S2 the positions: open centroids, group centroids, the positions of the retired cells (to 2 ulp)
!>   S3 the listed faces: area and normal of their open part (to 2 ulp; a closed face: area 0, its normal as it was);
!>      every other face as it was
!>   S4 the pieces of each 105 record and of each cut cell, in the order of the file: their count and summed area vector
!>   S5 the donors of every retired cell; the counts of the file
!>   S6 the closure of every cut cell from what is stored, the faces and the pieces: <= 1e-12 h^2
!> on MK-box (3-D, H inside G), thin (one cell 1e-3 of G's cell size thick: a 2-D mesh, whose closure is measured in
!> the side of a cell in its plane, h = sqrt(V / t)) and side (106 records, some donors in H's first ghost layer).
!> Then legs, each its own run of this program (the leg as its argument) on a copy of a pair's cut file with one value
!> changed, whose exit status and output are checked:
!>   closure     MK-box, a piece moved by 1e-8 h^2: refused, the cell does not close
!>   thin-1e-10  thin, a piece moved by 1e-10 h^2: read (1e-8 of the square of the cube root of the volume: a closure
!>               measured in that size would refuse it)
!>   thin-1e-8   thin, a piece moved by 1e-8 h^2: refused
!>   lone-in     MK-box, a cut cell in no group at open fraction 0.5 - 5e-10: read (round-off of one half)
!>   lone-out    the same at 0.5 - 2e-9: refused, below one half and in no group
!>   vol-in      MK-box, that cell's open volume 1 + 5e-10 of its volume: read (round-off of a fully open cell)
!>   vol-out     the same at 1 + 2e-9: refused, above the volume of the cell
!>   coarse      MK-box's BC file as the file of grid level 2: refused, a cut-overlap mesh runs on one level
!>   partner-in  MK-box, the active member of a group (no face of it listed) made a cut cell of open fraction
!>               0.5 - 5e-10: read (the other member of a group is not below one half within round-off)
!>   partner-out the same at 0.5 - 2e-9: refused, the group has no member at or above one half
!>   active-in   MK-box, the volume of an active member of a group 1 + 5e-10 of its cell's: read
!>   active-out  the same at 1 + 2e-9: refused, not the volume of the cell
!>   ret-donor   MK-box with a second pair, H cut by G, which retires the first donor of the first retired cell (its
!>               faces listed closed, its own RETIRED line): refused, a donor of a retired cell is a retired cell
!>   ret-106     MK-side, the same with the first interior donor of the first 106 record: refused, a 106 donor is a
!>               retired cell
!>   conn-ret-one MK-periodic (G's outer faces 201), G's cell (1, 6, 6) retired (its faces toward the cells of G listed
!>               closed, its RETIRED line, a donor in H): refused, its periodic record joins a retired cell to one that
!>               is not
!>   conn-ret-two the same with two periodic partners, (1, 2, 2) and (15, 2, 2), far from the owner's donors, retired:
!>               refused, its periodic record joins two retired cells
!>   conn-face   MK-periodic, G's cell (1, 6, 6) a cut cell open at 0.8 of its volume, its faces 1 (periodic) and 2
!>               listed with half their area (it closes): refused, a connection takes whole faces
!> Prints every assertion and exits non-zero if any failed.
program test_cut_reader
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use ICE_Global_m,          only: ngroups, ncond, ICE_phase_prefix
  use ICE_Advanced_Types_m,  only: ICE_domain_type
  use ICE_Mod_Allocate_Data, only: Allocate_Block
  use ICE_Mod_Metrics,       only: setup_metrics, meshType
  use ICE_IO_BC,             only: Setup_BC
  use ICE_IO_Cut,            only: Setup_Cut
  use Lib_ORION_data,        only: orion_data
  implicit none
  !> A block's volumes, and the area and normal of one direction's faces with the faces the expectation names, as they
  !> were before the reading
  type :: vol_copy
    real(R8), allocatable :: v(:,:,:)
  end type vol_copy
  type :: face_copy
    real(R8), allocatable :: A(:,:,:), N1(:,:,:), N2(:,:,:), N3(:,:,:)
    logical,  allocatable :: seen(:,:,:)
  end type face_copy
  character(len=512) :: exe, leg
  integer :: nfail = 0

  ngroups = 1
  allocate(ncond(1))
  ncond = 6

  call get_command_argument(0, exe)
  call get_command_argument(1, leg)
  if (len_trim(leg) > 0) then
    call run_leg(trim(leg))
    stop
  endif

  call check_pair('box')
  call check_pair('thin')
  call check_pair('side')

  call leg_refused('closure')
  call leg_read('thin-1e-10')
  call leg_refused('thin-1e-8')
  call leg_read('lone-in')
  call leg_refused('lone-out')
  call leg_read('vol-in')
  call leg_refused('vol-out')
  call leg_refused('coarse')
  call leg_read('partner-in')
  call leg_refused('partner-out')
  call leg_read('active-in')
  call leg_refused('active-out')
  call leg_refused('ret-donor')
  call leg_refused('ret-106')
  call leg_refused('conn-ret-one')
  call leg_refused('conn-ret-two')
  call leg_refused('conn-face')

  if (nfail > 0) then
    write(*,'(A,I0,A)') 'test_cut_reader: ', nfail, ' FAILED'
    error stop 1
  endif
  write(*,'(A)') 'test_cut_reader: PASS'

contains

  !> The mesh of a pair (INPUT/<pair>-mesh.txt: the number of blocks; per block its cells along i, j, k and its nodes
  !> along x, y, z) with its metrics, and an empty BC table of its size
  subroutine build(pair, grid)
    character(len=*),      intent(in)    :: pair
    type(ICE_domain_type), intent(inout) :: grid
    type(orion_data) :: io
    integer :: u, nb, b, n(3), i, j, k, nbound
    real(R8), allocatable :: x(:), y(:), z(:)

    open(newunit=u, file='INPUT/'//pair//'-mesh.txt', status='old', action='read')
    read(u, *) nb
    grid%nb = nb
    allocate(grid%blk(nb), io%block(nb))
    nbound = 0
    do b = 1, nb
      read(u, *) n
      allocate(x(0:n(1)), y(0:n(2)), z(0:n(3)))
      read(u, *) x
      read(u, *) y
      read(u, *) z
      io%block(b)%Ni = n(1) ; io%block(b)%Nj = n(2) ; io%block(b)%Nk = n(3)
      allocate(io%block(b)%mesh(3, 0:n(1), 0:n(2), 0:n(3)))
      do k = 0, n(3) ; do j = 0, n(2) ; do i = 0, n(1)
        io%block(b)%mesh(:, i, j, k) = [x(i), y(j), z(k)]
      enddo ; enddo ; enddo
      deallocate(x, y, z)
      grid%blk(b)%dim = n
      call Allocate_Block(grid%blk(b), n)
      grid%blk(b)%ib = b
      nbound = nbound + 2*(n(2)*n(3) + n(1)*n(3) + n(1)*n(2))
    enddo
    close(u)
    call setup_metrics(grid, io)
    allocate(grid%bc(nbound*ngroups), grid%n_bf(nb, 6))
  end subroutine build

  !> Read pair through Setup_BC and Setup_Cut and hold what is stored against INPUT/<pair>-expect.txt
  subroutine check_pair(pair)
    character(len=*), intent(in) :: pair
    type(ICE_domain_type), target :: grid
    type(vol_copy), allocatable :: vol0(:)
    type(face_copy), allocatable :: face0(:,:)
    character(len=512) :: line
    character(len=8) :: tag
    integer :: u, ios, b, d, i, j, k, f, n, q, c(4), cls, hold(3), mate(3), cnt(5), nlisted_ok, nghost
    integer :: bad(6), nd, lo(3), hi(3)
    real(R8) :: v, vg, x(3), A, Nv(3), S(3), Ssum(3), w, h, clo, worst

    call build(pair, grid)
    ICE_phase_prefix = pair//'-'
    call Setup_BC(grid, 1)
    ! The whole volumes and faces, before the reader replaces some of them
    allocate(vol0(grid%nb), face0(grid%nb, 3))
    do b = 1, grid%nb
      vol0(b)%v = grid%blk(b)%vol
      do d = 1, 3
        lo = lbound(grid%blk(b)%dir(d)%f)
        hi = ubound(grid%blk(b)%dir(d)%f)
        allocate(face0(b, d)%A(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), face0(b, d)%N1(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), &
                 face0(b, d)%N2(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), face0(b, d)%N3(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)))
        allocate(face0(b, d)%seen(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), source=.false.)
        face0(b, d)%A  = grid%blk(b)%dir(d)%f%A
        face0(b, d)%N1 = grid%blk(b)%dir(d)%f%N(1)
        face0(b, d)%N2 = grid%blk(b)%dir(d)%f%N(2)
        face0(b, d)%N3 = grid%blk(b)%dir(d)%f%N(3)
      enddo
    enddo
    call Setup_Cut(grid)
    call check(allocated(grid%cut), pair//': the cut file read')
    if (.not. allocated(grid%cut)) return

    bad = 0
    nlisted_ok = 0
    open(newunit=u, file='INPUT/'//pair//'-expect.txt', status='old', action='read')
    do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      read(line, *) tag
      select case (trim(tag))
      case ('COUNTS')
        read(line, *) tag, cnt
        call check(all(cnt == [grid%cut%ncut, grid%cut%nret, grid%cut%ngroup, grid%cut%nface, grid%cut%npiece]), &
                   pair//' S5: the counts of cut cells, retired cells, groups, faces and pieces')
        call check(count(grid%blk(1)%cut_cls == 1) == cnt(1) .and. count(grid%blk(1)%cut_cls == 2) == cnt(2) .and. &
                   count(grid%blk(2)%cut_cls /= 0) == 0, pair//' S1: the classes of the blocks count the file''s')
      case ('C')
        read(line, *) tag, c, cls, hold, mate, v, vg, x
        associate (blk => grid%blk(c(1)))
          if (blk%cut_cls(c(2), c(3), c(4)) /= cls) bad(1) = bad(1) + 1
          if (any(blk%cut_hold(:, c(2), c(3), c(4)) /= hold)) bad(1) = bad(1) + 1
          if (any(blk%cut_mate(:, c(2), c(3), c(4)) /= mate)) bad(1) = bad(1) + 1
          if (cls == 1 .and. blk%vol(c(2), c(3), c(4)) /= v) bad(1) = bad(1) + 1
          if (any(mate /= 0)) then
            w = blk%vol(c(2), c(3), c(4)) + blk%vol(mate(1), mate(2), mate(3))
            if (blk%cut_vgrp(c(2), c(3), c(4)) /= w .or. .not. abs(vg/w - 1._R8) <= 1.e-9_R8) bad(1) = bad(1) + 1
          elseif (cls /= 2 .and. blk%cut_vgrp(c(2), c(3), c(4)) /= vg) then
            bad(1) = bad(1) + 1
          endif
          if (any(abs(blk%cut_x(:, c(2), c(3), c(4)) - x) > 2*spacing(abs(x)))) bad(2) = bad(2) + 1
        end associate
      case ('F')
        read(line, *) tag, b, d, i, j, k, A, Nv
        face0(b, d)%seen(i, j, k) = .true.
        associate (fc => grid%blk(b)%dir(d)%f(i, j, k))
          if (abs(fc%A - A) > 2*spacing(A)) bad(3) = bad(3) + 1
          if (A > 0._R8) then
            if (any(abs(fc%N - Nv) > 2*spacing(1._R8))) bad(3) = bad(3) + 1
          else
            if (any(fc%N /= [face0(b, d)%N1(i, j, k), face0(b, d)%N2(i, j, k), face0(b, d)%N3(i, j, k)])) &
              bad(3) = bad(3) + 1
          endif
        end associate
        nlisted_ok = nlisted_ok + 1
      case ('P')
        read(line, *) tag, c, f, n, S
        q = record(grid, c, f)
        if (q == 0) then
          bad(4) = bad(4) + 1
        else
          Ssum = 0._R8
          do i = grid%cut%rec_first(q), grid%cut%rec_first(q + 1) - 1
            Ssum = Ssum + grid%cut%pc_S(:, grid%cut%rec_pc(i))
            if (any(grid%cut%pc_h(:, grid%cut%rec_pc(i)) /= [c, f])) bad(4) = bad(4) + 1
          enddo
          if (grid%cut%rec_first(q + 1) - grid%cut%rec_first(q) /= n) bad(4) = bad(4) + 1
          if (any(abs(Ssum - S) > 2*spacing(maxval(abs(S))))) bad(4) = bad(4) + 1
        endif
      case ('Q')
        read(line, *) tag, c, n, S
        q = cut_number(grid, c)
        if (q == 0) then
          bad(4) = bad(4) + 1
        else
          Ssum = 0._R8
          do i = grid%cut%cell_first(q), grid%cut%cell_first(q + 1) - 1
            Ssum = Ssum + grid%cut%pc_S(:, grid%cut%cell_pc(i))
            if (any(grid%cut%pc_g(:, grid%cut%cell_pc(i)) /= c)) bad(4) = bad(4) + 1
          enddo
          if (grid%cut%cell_first(q + 1) - grid%cut%cell_first(q) /= n) bad(4) = bad(4) + 1
          if (any(abs(Ssum - S) > 2*spacing(maxval(abs(S))))) bad(4) = bad(4) + 1
        endif
      case ('R')
        read(line, *) tag, c, nd
        q = 0
        do i = 1, grid%cut%nret
          if (all(grid%cut%ret(:, i) == c)) q = i
        enddo
        if (q == 0) then
          bad(5) = bad(5) + 1
        elseif (grid%cut%ret_first(q + 1) - grid%cut%ret_first(q) /= nd) then
          bad(5) = bad(5) + 1
        endif
        do i = 1, nd
          read(u, '(A)') line
          read(line, *) tag, c, w
          if (q > 0) then
            n = grid%cut%ret_first(q) + i - 1
            if (any(grid%cut%ret_d(:, n) /= c) .or. grid%cut%ret_w(n) /= w) bad(5) = bad(5) + 1
          endif
        enddo
      end select
    enddo
    close(u)
    call check(bad(1) == 0, pair//' S1: classes, holders, other members, open volumes and group volumes as expected')
    call check(bad(2) == 0, pair//' S2: open centroids, group centroids and retired positions to 2 ulp')
    call check(bad(3) == 0 .and. nlisted_ok == grid%cut%nface, pair//' S3: area and normal of every listed face')
    call check(bad(4) == 0, pair//' S4: the pieces of every 105 record and of every cut cell, in the order of the file')
    call check(bad(5) == 0, pair//' S5: the donors of every retired cell')

    ! the cells and faces the file does not name are as they were
    n = 0
    do b = 1, grid%nb
      n = n + count(grid%blk(b)%cut_cls /= 1 .and. grid%blk(b)%vol /= vol0(b)%v)
      do d = 1, 3
        n = n + count(.not. face0(b, d)%seen .and. (grid%blk(b)%dir(d)%f%A /= face0(b, d)%A .or. &
                      grid%blk(b)%dir(d)%f%N(1) /= face0(b, d)%N1 .or. grid%blk(b)%dir(d)%f%N(2) /= face0(b, d)%N2 .or. &
                      grid%blk(b)%dir(d)%f%N(3) /= face0(b, d)%N3))
      enddo
    enddo
    call check(n == 0, pair//' S1, S3: every other volume and face as it was')

    ! S6: the closure of every cut cell from the stored faces and pieces, in ATLAS's cell size
    worst = 0._R8
    do q = 1, grid%cut%ncut
      c = grid%cut%cut(:, q)
      S = 0._R8
      do d = 1, 3
        i = c(2) ; j = c(3) ; k = c(4)
        associate (fu => grid%blk(c(1))%dir(d)%f(i, j, k))
          S = S + fu%A*fu%N
        end associate
        if (d == 1) i = i - 1
        if (d == 2) j = j - 1
        if (d == 3) k = k - 1
        associate (fd => grid%blk(c(1))%dir(d)%f(i, j, k))
          S = S - fd%A*fd%N
        end associate
      enddo
      do i = grid%cut%cell_first(q), grid%cut%cell_first(q + 1) - 1
        S = S - grid%cut%pc_S(:, grid%cut%cell_pc(i))
      enddo
      h = size_of(grid, c, vol0(c(1))%v(c(2), c(3), c(4)))
      clo = norm2(S)/h**2
      worst = max(worst, clo)
    enddo
    write(*,'(A,ES10.3,A)') '  '//pair//' S6: largest closure from what is stored ', worst, ' h^2'
    call check(worst <= 1.e-12_R8, pair//' S6: every cut cell closes from what is stored to 1e-12 h^2')

    ! the 106 donors in the owner's first ghost layer, read (they are on side only)
    nghost = 0
    do n = 1, size(grid%bc)
      if (grid%bc(n)%type /= 106) cycle
      do i = 1, sum(grid%bc(n)%ni)
        if (any(grid%bc(n)%donorID(i, 2:4) < 1 .or. grid%bc(n)%donorID(i, 2:4) > grid%blk(grid%bc(n)%donorID(i, 1))%dim)) &
          nghost = nghost + 1
      enddo
    enddo
    if (pair == 'side') call check(nghost > 0, pair//': 106 donors in the owner''s first ghost layer read ('// &
                                   trim(i2s(nghost))//')')
  end subroutine check_pair

  !> One leg, in this process: a copy of a pair's files under the leg's prefix with one value changed, then the
  !> reading. Prints the line the refusal must print (EXPECT ...) before the reading and "read" after it.
  subroutine run_leg(name)
    character(len=*), intent(in) :: name
    type(ICE_domain_type), target :: grid
    character(len=512), allocatable :: lines(:)
    character(len=:), allocatable :: pair
    integer :: p, c(4), ia(9), cls, grp, q, hc(4), rc(4), nd, nrec
    real(R8) :: ra(6), h, delta, frac
    character(len=200) :: msg
    character(len=512) :: nl

    pair = 'box'
    if (name(1:min(4, len(name))) == 'thin') pair = 'thin'
    if (name == 'ret-106') pair = 'side'
    if (name(1:min(5, len(name))) == 'conn-') pair = 'periodic'
    call build(pair, grid)
    call read_lines('INPUT/'//pair//'-cut.txt', lines)
    select case (name)
    case ('closure', 'thin-1e-10', 'thin-1e-8')
      delta = 1.e-8_R8
      if (name == 'thin-1e-10') delta = 1.e-10_R8
      p = first_of(lines, 'PIECES') + 1
      read(lines(p), *) ia(1:9), ra(1:6)
      c = ia(6:9)
      h = size_of(grid, c, grid%blk(c(1))%vol(c(2), c(3), c(4)))
      q = maxloc(abs(ra(1:3)), 1)
      ra(q) = ra(q) + delta*h**2
      write(lines(p), '(9I8,6ES24.16)') ia(1:9), ra(1:6)
      write(msg, '(ES10.3)') delta
      msg = ' does not close: |open faces - pieces| = '//trim(adjustl(msg))//' h^2 > 1e-9 h^2'
      write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-cut.txt: cut cell '//cell_txt(c)//trim(msg)
    case ('lone-in', 'lone-out')
      frac = 0.5_R8 - 5.e-10_R8
      if (name == 'lone-out') frac = 0.5_R8 - 2.e-9_R8
      do p = first_of(lines, 'CELLS') + 1, first_of(lines, 'FACES') - 1
        read(lines(p), *) c, cls, grp, ra(1:4)
        if (cls == 1 .and. grp == 0) exit
      enddo
      ra(1) = frac*grid%blk(c(1))%vol(c(2), c(3), c(4))
      write(lines(p), '(6I8,4ES24.16)') c, cls, grp, ra(1:4)
      write(msg, '(A,F12.10,A)') ' has open fraction ', ra(1)/grid%blk(c(1))%vol(c(2), c(3), c(4)), &
        ', below 0.5, and no group'
      write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-cut.txt: cut cell '//cell_txt(c)//trim(msg)
    case ('vol-in', 'vol-out')
      frac = 1._R8 + 5.e-10_R8
      if (name == 'vol-out') frac = 1._R8 + 2.e-9_R8
      do p = first_of(lines, 'CELLS') + 1, first_of(lines, 'FACES') - 1
        read(lines(p), *) c, cls, grp, ra(1:4)
        if (cls == 1 .and. grp == 0) exit
      enddo
      h = grid%blk(c(1))%vol(c(2), c(3), c(4))
      ra(1) = frac*h
      write(lines(p), '(6I8,4ES24.16)') c, cls, grp, ra(1:4)
      write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-cut.txt: cut cell '//cell_txt(c)//': open volume '// &
        e3(ra(1))//' above the volume of the cell, '//e3(h)//', by '//e3(ra(1)/h - 1._R8)//' of it, more than 1e-9'
    case ('partner-in', 'partner-out')
      frac = 0.5_R8 - 5.e-10_R8
      if (name == 'partner-out') frac = 0.5_R8 - 2.e-9_R8
      p = bare_active(lines)
      read(lines(p), *) c, cls, grp, ra(1:4)
      ra(1) = frac*grid%blk(c(1))%vol(c(2), c(3), c(4))
      write(lines(p), '(6I8,4ES24.16)') c, 1, grp, ra(1:4)
      write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-cut.txt: group '//trim(i2s(grp))//' is not two face '// &
        'neighbours with one small cut cell'
    case ('active-in', 'active-out')
      frac = 1._R8 + 5.e-10_R8
      if (name == 'active-out') frac = 1._R8 + 2.e-9_R8
      do p = first_of(lines, 'CELLS') + 1, first_of(lines, 'FACES') - 1
        read(lines(p), *) c, cls, grp, ra(1:4)
        if (cls == 0) exit
      enddo
      h = grid%blk(c(1))%vol(c(2), c(3), c(4))
      ra(1) = frac*h
      write(lines(p), '(6I8,4ES24.16)') c, cls, grp, ra(1:4)
      write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-cut.txt: active cell '//cell_txt(c)//' of group '// &
        trim(i2s(grp))//': volume '//e3(ra(1))//', not the volume of the cell, '//e3(h)//', by '// &
        e3(ra(1)/h - 1._R8)//' of it, more than 1e-9'
    case ('ret-donor')
      p = first_of(lines, 'RETIRED')
      read(lines(p + 1), *) rc, nd
      read(lines(p + 2), *) hc
      call retire(lines, grid, hc)
      p = first_of(lines, 'RETIRED') + 2
      write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-cut.txt line '//trim(i2s(p))//' (RETIRED): the donor '// &
        cell_txt(hc)//' of the retired cell '//cell_txt(rc)//' is a retired cell'
    case ('ret-106')
      call first_106_donor('INPUT/side-bc.txt', grid, nrec, hc)
      call retire(lines, grid, hc)
      write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-bc.txt record '//trim(i2s(nrec))//' (code 106): donor '// &
        cell_txt(hc)//' is a retired cell'
    case ('conn-ret-one', 'conn-ret-two')
      hc = [1, 1, 6, 6]
      ! two partners far from the owner's donors: (1, 2, 2) and (15, 2, 2)
      if (name == 'conn-ret-two') hc = [1, 1, 2, 2]
      call retire_cut(lines, grid, hc)
      if (name == 'conn-ret-two') call retire_cut(lines, grid, [1, grid%blk(1)%dim(1), 2, 2])
      call first_conn('INPUT/periodic-bc.txt', hc, nrec, rc, nd)
      if (name == 'conn-ret-one') then
        write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-bc.txt record '//trim(i2s(nrec))//' (code 201) joins '// &
          'the retired cell '//cell_txt(hc)//' to the cell '//cell_txt(rc)//': the cut region of a cut block may not '// &
          'reach a connection or periodic face of that block in this version'
      else
        write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-bc.txt record '//trim(i2s(nrec))//' (code 201) joins '// &
          'the retired cells '//cell_txt(hc)//' and '//cell_txt(rc)//': the cut region of a cut block may not reach '// &
          'a connection or periodic face of that block in this version'
      endif
    case ('conn-face')
      hc = [1, 1, 6, 6]
      h = grid%blk(1)%vol(1, 6, 6)
      write(nl, '(6I8,4ES24.16)') hc, 1, 0, 0.8_R8*h, grid%blk(1)%node(1, 6, 6)%c
      call insert(lines, first_of(lines, 'FACES'), nl)
      call bump(lines, first_of(lines, 'CELLS'), 1)
      do q = 0, 1
        write(nl, '(5I8,6ES24.16)') 1, 1, q, 6, 6, 0.5_R8*grid%blk(1)%dir(1)%f(q, 6, 6)%A, 0._R8, 0._R8, &
          grid%blk(1)%node(1, 6, 6)%c
        call insert(lines, first_of(lines, 'PIECES'), nl)
        call bump(lines, first_of(lines, 'FACES'), 1)
      enddo
      call first_conn('INPUT/periodic-bc.txt', hc, nrec, rc, nd)
      write(*,'(A)') 'EXPECT [ERROR] ICE: INPUT/'//name//'-bc.txt record '//trim(i2s(nrec))//' (code 201): face '// &
        trim(i2s(nd))//' of the cell '//cell_txt(hc)//', which INPUT/'//name//'-cut.txt lists (FACES): a '// &
        'connection takes whole faces'
    case ('coarse')
      write(*,'(A)') 'EXPECT [ERROR] ICE: boundary code 105/106 (cut-overlap) is not supported by this version'
      call execute_command_line('cp INPUT/box-bc.txt INPUT/coarse-bc2.txt')
      ICE_phase_prefix = 'coarse-'
      call Setup_BC(grid, 2)
      write(*,'(A)') 'test_cut_reader: leg '//name//' read'
      return
    case default
      write(*,'(A)') 'test_cut_reader: no leg '//name
      error stop 2
    end select
    call write_lines('INPUT/'//name//'-cut.txt', lines)
    call execute_command_line('cp INPUT/'//pair//'-bc.txt INPUT/'//name//'-bc.txt')
    ICE_phase_prefix = name//'-'
    call Setup_BC(grid, 1)
    call Setup_Cut(grid)
    write(*,'(A)') 'test_cut_reader: leg '//name//' read'
  end subroutine run_leg

  !> The CELLS line of the first active member of a group none of whose faces FACES lists: made a cut cell, it closes
  !> with its whole faces and no piece
  integer function bare_active(lines)
    character(len=512), intent(in) :: lines(:)
    integer :: p, q, c(4), cls, grp, f(5), up(3)
    logical :: listed
    do p = first_of(lines, 'CELLS') + 1, first_of(lines, 'FACES') - 1
      read(lines(p), *) c, cls, grp
      if (cls /= 0) cycle
      listed = .false.
      do q = first_of(lines, 'FACES') + 1, first_of(lines, 'PIECES') - 1
        read(lines(q), *) f
        up = f(3:5)
        up(f(2)) = up(f(2)) + 1
        if (f(1) == c(1) .and. (all(f(3:5) == c(2:4)) .or. all(up == c(2:4)))) listed = .true.
      enddo
      if (.not. listed) then
        bare_active = p
        return
      endif
    enddo
    write(*,'(A)') 'test_cut_reader: no active member without a listed face'
    error stop 2
  end function bare_active

  !> Cell hc of the owner block (block 2) retired by a second pair, block 2 cut by block 1: the pair, its CELLS line,
  !> its faces toward the other cells of its block listed closed, and its RETIRED line, one donor in block 1 (its last
  !> cell, active in every pair of test/Cut)
  subroutine retire(lines, grid, hc)
    character(len=512), allocatable, intent(inout) :: lines(:)
    type(ICE_domain_type), intent(in) :: grid
    integer, intent(in) :: hc(4)
    character(len=512) :: nl
    integer :: d, e, nb(3), idx(3)
    write(nl, '(2I8,ES24.16,I8)') 1, 2, 1._R8, 0
    call insert(lines, first_of(lines, 'CELLS'), nl)
    call bump(lines, first_of(lines, 'PAIRS'), 1)
    write(nl, '(6I8,4ES24.16)') hc, 2, 0, 0._R8, grid%blk(hc(1))%node(hc(2), hc(3), hc(4))%c
    call insert(lines, first_of(lines, 'FACES'), nl)
    call bump(lines, first_of(lines, 'CELLS'), 1)
    do d = 1, 3
      do e = 0, 1
        nb = hc(2:4)
        nb(d) = nb(d) + 2*e - 1
        if (nb(d) < 1 .or. nb(d) > grid%blk(hc(1))%dim(d)) cycle
        idx = hc(2:4)
        idx(d) = idx(d) - 1 + e
        write(nl, '(5I8,6ES24.16)') hc(1), d, idx, 0._R8, 0._R8, 0._R8, 0._R8, 0._R8, 0._R8
        call insert(lines, first_of(lines, 'PIECES'), nl)
        call bump(lines, first_of(lines, 'FACES'), 1)
      enddo
    enddo
    write(nl, '(5I8)') hc, 1
    call insert(lines, size(lines) + 1, nl)
    write(nl, '(4I8,ES24.16)') 1, grid%blk(1)%dim, 1._R8
    call insert(lines, size(lines) + 1, nl)
    call bump(lines, first_of(lines, 'RETIRED'), 1)
  end subroutine retire

  !> Cell hc of the cut block (block 1) retired: its CELLS line, its faces toward the other cells of its block listed
  !> closed, and its RETIRED line, one donor in the owner (block 2, its first cell)
  subroutine retire_cut(lines, grid, hc)
    character(len=512), allocatable, intent(inout) :: lines(:)
    type(ICE_domain_type), intent(in) :: grid
    integer, intent(in) :: hc(4)
    character(len=512) :: nl
    integer :: d, e, nb(3), idx(3)
    write(nl, '(6I8,4ES24.16)') hc, 2, 0, 0._R8, grid%blk(hc(1))%node(hc(2), hc(3), hc(4))%c
    call insert(lines, first_of(lines, 'FACES'), nl)
    call bump(lines, first_of(lines, 'CELLS'), 1)
    do d = 1, 3
      do e = 0, 1
        nb = hc(2:4)
        nb(d) = nb(d) + 2*e - 1
        if (nb(d) < 1 .or. nb(d) > grid%blk(hc(1))%dim(d)) cycle
        idx = hc(2:4)
        idx(d) = idx(d) - 1 + e
        write(nl, '(5I8,6ES24.16)') hc(1), d, idx, 0._R8, 0._R8, 0._R8, 0._R8, 0._R8, 0._R8
        call insert(lines, first_of(lines, 'PIECES'), nl)
        call bump(lines, first_of(lines, 'FACES'), 1)
      enddo
    enddo
    write(nl, '(5I8)') hc, 1
    call insert(lines, size(lines) + 1, nl)
    write(nl, '(4I8,ES24.16)') 2, 1, 1, 1, 1._R8
    call insert(lines, size(lines) + 1, nl)
    call bump(lines, first_of(lines, 'RETIRED'), 1)
  end subroutine retire_cut

  !> The record number of the first connection or periodic record of a BC file with the cell c4 on one of its sides,
  !> the cell on its other side, and the face of c4 it joins
  subroutine first_conn(file, c4, nrec, other, face)
    character(len=*), intent(in) :: file
    integer, intent(in) :: c4(4)
    integer, intent(out) :: nrec, other(4), face
    character(len=512), allocatable :: bl(:)
    integer :: p, hdr(6), pl(5), n2(2)
    call read_lines(file, bl)
    nrec = 0
    p = 1
    do while (p <= size(bl))
      if (len_trim(bl(p)) == 0) then
        p = p + 1
        cycle
      endif
      read(bl(p), *) hdr
      nrec = nrec + 1
      p = p + 1
      select case (hdr(6))
      case (101, 201)
        read(bl(p), *) pl
        p = p + 1
        if (all(hdr(1:4) == c4)) then
          other = pl(1:4)
          face  = hdr(5)
          return
        elseif (all(pl(1:4) == c4)) then
          other = hdr(1:4)
          face  = pl(5)
          return
        endif
      case (102, 105, 106)
        read(bl(p), *) n2
        p = p + 1 + sum(n2)
      case (401:403, 411, 413)
        p = p + 1
      end select
    enddo
    write(*,'(A)') 'test_cut_reader: no connection record of the cell '//cell_txt(c4)//' in '//file
    error stop 2
  end subroutine first_conn

  !> The record number of the first 106 record of a BC file with a donor inside its block, and that donor
  subroutine first_106_donor(file, grid, nrec, hc)
    character(len=*), intent(in) :: file
    type(ICE_domain_type), intent(in) :: grid
    integer, intent(out) :: nrec, hc(4)
    character(len=512), allocatable :: bl(:)
    integer :: p, q, hdr(6), n2(2), dc(4)
    real(R8) :: w
    call read_lines(file, bl)
    nrec = 0
    p = 1
    do while (p <= size(bl))
      if (len_trim(bl(p)) == 0) then
        p = p + 1
        cycle
      endif
      read(bl(p), *) hdr
      nrec = nrec + 1
      p = p + 1
      select case (hdr(6))
      case (102, 105, 106)
        read(bl(p), *) n2
        p = p + 1
        do q = p, p + sum(n2) - 1
          read(bl(q), *) dc, w
          if (hdr(6) == 106 .and. all(dc(2:4) >= 1 .and. dc(2:4) <= grid%blk(dc(1))%dim)) then
            hc = dc
            return
          endif
        enddo
        p = p + sum(n2)
      case (101, 201, 401:403, 411, 413)
        p = p + 1
      end select
    enddo
    write(*,'(A)') 'test_cut_reader: no 106 record with a donor inside its block in '//file
    error stop 2
  end subroutine first_106_donor

  !> lines(p) becomes text, the lines from p on one further (through an allocated copy: a cut file's lines do not
  !> fit a compiler's stack temporary)
  subroutine insert(lines, p, text)
    character(len=512), allocatable, intent(inout) :: lines(:)
    integer, intent(in) :: p
    character(len=512), intent(in) :: text
    character(len=512), allocatable :: grown(:)
    allocate(grown(size(lines) + 1))
    grown(1:p - 1) = lines(1:p - 1)
    grown(p) = text
    grown(p + 1:) = lines(p:)
    call move_alloc(grown, lines)
  end subroutine insert

  !> The count of the section header at line p raised by n
  subroutine bump(lines, p, n)
    character(len=512), intent(inout) :: lines(:)
    integer, intent(in) :: p, n
    character(len=16) :: key
    integer :: cnt
    read(lines(p), *) key, cnt
    write(lines(p), '(A,I8)') trim(key), cnt + n
  end subroutine bump

  !> A leg the reader must refuse: exit status not 0, and its output holds the line the leg expects, whole
  subroutine leg_refused(name)
    character(len=*), intent(in) :: name
    logical :: found
    integer :: st
    character(len=:), allocatable :: want
    call run_child(name, st, want, found)
    call check(st /= 0 .and. found .and. len(want) > 0, 'leg '//name//': refused (exit '//trim(i2s(st))//') with '// &
               want)
  end subroutine leg_refused

  !> A leg the reader must read: exit status 0 and the line "read"
  subroutine leg_read(name)
    character(len=*), intent(in) :: name
    logical :: found
    integer :: st
    character(len=:), allocatable :: want
    call run_child(name, st, want, found)
    call check(st == 0 .and. has_line('leg-'//name//'.log', 'test_cut_reader: leg '//name//' read') .and. .not. found, &
               'leg '//name//': read (exit '//trim(i2s(st))//')')
  end subroutine leg_read

  !> Run the leg, its output into leg-<name>.log: its exit status, the line it expects and whether the output holds
  !> that line whole
  subroutine run_child(name, st, want, found)
    character(len=*), intent(in) :: name
    integer, intent(out) :: st
    character(len=:), allocatable, intent(out) :: want
    logical, intent(out) :: found
    character(len=512), allocatable :: lines(:)
    integer :: q
    call execute_command_line(trim(exe)//' '//name//' > leg-'//name//'.log 2>&1', exitstat=st)
    call read_lines('leg-'//name//'.log', lines)
    want = ''
    do q = 1, size(lines)
      if (lines(q)(1:7) == 'EXPECT ') want = trim(lines(q)(8:))
    enddo
    found = .false.
    if (len(want) > 0) found = has_line('leg-'//name//'.log', want)
  end subroutine run_child

  logical function has_line(file, text)
    character(len=*), intent(in) :: file, text
    character(len=512), allocatable :: lines(:)
    integer :: q
    call read_lines(file, lines)
    has_line = .false.
    do q = 1, size(lines)
      if (trim(lines(q)) == text) has_line = .true.
    enddo
  end function has_line

  subroutine read_lines(file, lines)
    character(len=*), intent(in) :: file
    character(len=512), allocatable, intent(out) :: lines(:)
    character(len=512) :: buf
    integer :: u, ios, n
    n = 0
    open(newunit=u, file=file, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      allocate(lines(0))
      return
    endif
    do
      read(u, '(A)', iostat=ios) buf
      if (ios /= 0) exit
      n = n + 1
    enddo
    rewind(u)
    allocate(lines(n))
    do n = 1, size(lines)
      read(u, '(A)') lines(n)
    enddo
    close(u)
  end subroutine read_lines

  subroutine write_lines(file, lines)
    character(len=*), intent(in) :: file
    character(len=512), intent(in) :: lines(:)
    integer :: u, n
    open(newunit=u, file=file, status='replace', action='write')
    do n = 1, size(lines)
      write(u, '(A)') trim(lines(n))
    enddo
    close(u)
  end subroutine write_lines

  !> The line of a section's header
  integer function first_of(lines, key)
    character(len=*), intent(in) :: lines(:), key
    integer :: q
    first_of = 0
    do q = 1, size(lines)
      if (index(lines(q), key) == 1) then
        first_of = q
        return
      endif
    enddo
  end function first_of

  !> ATLAS's size of a cell for its closure: the cube root of its volume v on a 3-D mesh, sqrt(v / t) on a 2-D one
  real(R8) function size_of(grid, c, v)
    type(ICE_domain_type), intent(in) :: grid
    integer,  intent(in) :: c(4)
    real(R8), intent(in) :: v
    real(R8) :: t
    integer  :: a, b
    if (meshType == 3) then
      size_of = v**(1._R8/3._R8)
    else
      t = 0._R8
      do b = 0, 1 ; do a = 0, 1
        t = t + norm2(grid%blk(c(1))%node(c(2)-1+a, c(3)-1+b, c(4))%c - grid%blk(c(1))%node(c(2)-1+a, c(3)-1+b, c(4)-1)%c)
      enddo ; enddo
      size_of = sqrt(v/(t/4._R8))
    endif
  end function size_of

  !> The boundary cell of grid%bc whose 105 record is cell c, face f (0 if none)
  integer function record(grid, c, f)
    type(ICE_domain_type), intent(in) :: grid
    integer, intent(in) :: c(4), f
    integer :: n
    record = 0
    do n = 1, size(grid%bc)/ngroups
      associate (r => grid%bc((n - 1)*ngroups + 1))
        if (r%type == 105 .and. r%b == c(1) .and. r%i == c(2) .and. r%j == c(3) .and. r%k == c(4) .and. r%f == f) &
          record = n
      end associate
    enddo
  end function record

  !> The number of cell c among the cut cells of grid%cut (0 if it is not one)
  integer function cut_number(grid, c)
    type(ICE_domain_type), intent(in) :: grid
    integer, intent(in) :: c(4)
    integer :: q
    cut_number = 0
    do q = 1, grid%cut%ncut
      if (all(grid%cut%cut(:, q) == c)) cut_number = q
    enddo
  end function cut_number

  function cell_txt(c) result(s)
    integer, intent(in) :: c(4)
    character(len=:), allocatable :: s
    s = '(block '//trim(i2s(c(1)))//', cell '//trim(i2s(c(2)))//' '//trim(i2s(c(3)))//' '//trim(i2s(c(4)))//')'
  end function cell_txt

  !> A value as the reader prints it (ES10.3, the blanks dropped)
  function e3(x) result(s)
    real(R8), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: buf
    write(buf, '(ES10.3)') x
    s = trim(adjustl(buf))
  end function e3

  function i2s(n) result(s)
    integer, intent(in) :: n
    character(len=16) :: s
    write(s, '(I0)') n
  end function i2s

  subroutine check(ok, text)
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: text
    if (ok) then
      write(*,'(A)') '  PASS  '//text
    else
      write(*,'(A)') '  FAIL  '//text
      nfail = nfail + 1
    endif
  end subroutine check

end program test_cut_reader

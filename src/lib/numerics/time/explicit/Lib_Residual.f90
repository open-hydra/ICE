module ICE_Lib_Residual
  use, intrinsic :: iso_fortran_env, only : I4 => int32, R8 => real64
  use ICE_Mod_MPI, only: is_local_block
  use ICE_Global_m
  use ICE_Advanced_Types_m

  implicit none
  private
  public :: zero_residual, compute_residual, add_births

contains

  subroutine zero_residual(grid, p)
    use ICE_Mod_ThreadGroups, only: n_tgroups
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in)  :: p
    integer(kind=I4) :: b, i, j, k

    if (n_tgroups > 1) then
      call zero_residual_grouped(grid, p)
      return
    end if

    !$OMP PARALLEL
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle

      !$OMP DO COLLAPSE (3) schedule(runtime)
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)

        grid%blk(b)%cond_phase(p)%residual(1:ncond(p),i,j,k) = 0._R8

      enddo ; enddo ; enddo
      !$OMP END DO nowait
    enddo
    !$OMP END PARALLEL

  end subroutine zero_residual


  !> The residual of the stage. The slots frozen at set-up (setup_freeze) are not integrated: their
  !> residual is zero, and residual smoothing keeps it zero.
  subroutine compute_residual(grid, p)
    use ICE_Mod_ThreadGroups, only: n_tgroups
    use ICE_Mod_Freeze,       only: nfrozen, frozen
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in)  :: p
    integer(kind=I4) :: b, i, j, k, nf

    if (n_tgroups > 1) then
      call compute_residual_grouped(grid, p)
      return
    end if

    nf = 0
    if (allocated(nfrozen)) nf = nfrozen(p)

    !$OMP PARALLEL
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle

      !$omp do collapse (3) schedule(runtime)
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)

        if (allocated(grid%blk(b)%cut_cls)) then
          if (apart(grid%blk(b), i, j, k)) cycle
        end if
        call compute_residual_(grid%blk(b)%cond_phase(p)%source(1:ncond(p),i,j,k),  &
                               grid%blk(b)%cond_phase(p)%dt(i,j,k),                 &
                               grid%blk(b)%vol(i,j,k),                              &
                               grid%blk(b)%cond_phase(p)%residual(1:ncond(p),i,j,k) )
        if (nf > 0) grid%blk(b)%cond_phase(p)%residual(frozen(1:nf,p),i,j,k) = 0._R8

      enddo ; enddo ; enddo
      !$omp end do nowait
    enddo
    !$OMP END PARALLEL
    if (allocated(grid%cut)) call group_residual(grid, p, nf)

  end subroutine compute_residual


  !> zero_residual with thread groups: each thread sweeps its slice of its group's blocks.
  subroutine zero_residual_grouped(grid, p)
    use ICE_Mod_ThreadGroups, only: n_tgroups, tg_first, tg_blocks, thread_group, cell_slice
    !$ use omp_lib, only: omp_get_thread_num
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in)  :: p
    integer(kind=I4) :: b, i, j, k, n, tid, g, m, s, i1, j1, k1, i2, j2, k2

    !$OMP PARALLEL PRIVATE(b, i, j, k, n, tid, g, m, s, i1, j1, k1, i2, j2, k2)
    tid = 0
    !$ tid = omp_get_thread_num()
    call thread_group(tid, g, m, s)
    do n = tg_first(g), tg_first(g+1) - 1
      b = tg_blocks(n)
      call cell_slice(grid%blk(b)%dim, m, s, i1, j1, k1, i2, j2, k2)
      do k = k1, k2
      do j = merge(j1, 1, k == k1), merge(j2, grid%blk(b)%dim(2), k == k2)
      do i = merge(i1, 1, k == k1 .and. j == j1), merge(i2, grid%blk(b)%dim(1), k == k2 .and. j == j2)
          grid%blk(b)%cond_phase(p)%residual(1:ncond(p),i,j,k) = 0._R8
      enddo ; enddo ; enddo
    enddo
    !$OMP END PARALLEL

  end subroutine zero_residual_grouped


  !> compute_residual with thread groups: each thread sweeps its slice of its group's blocks.
  subroutine compute_residual_grouped(grid, p)
    use ICE_Mod_ThreadGroups, only: n_tgroups, tg_first, tg_blocks, thread_group, cell_slice
    use ICE_Mod_Freeze,       only: nfrozen, frozen
    !$ use omp_lib, only: omp_get_thread_num
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in)  :: p
    integer(kind=I4) :: b, i, j, k, n, tid, g, m, s, i1, j1, k1, i2, j2, k2, nf

    nf = 0
    if (allocated(nfrozen)) nf = nfrozen(p)

    !$OMP PARALLEL PRIVATE(b, i, j, k, n, tid, g, m, s, i1, j1, k1, i2, j2, k2)
    tid = 0
    !$ tid = omp_get_thread_num()
    call thread_group(tid, g, m, s)
    do n = tg_first(g), tg_first(g+1) - 1
      b = tg_blocks(n)
      call cell_slice(grid%blk(b)%dim, m, s, i1, j1, k1, i2, j2, k2)
      do k = k1, k2
      do j = merge(j1, 1, k == k1), merge(j2, grid%blk(b)%dim(2), k == k2)
      do i = merge(i1, 1, k == k1 .and. j == j1), merge(i2, grid%blk(b)%dim(1), k == k2 .and. j == j2)
          if (allocated(grid%blk(b)%cut_cls)) then
            if (apart(grid%blk(b), i, j, k)) cycle
          end if
          call compute_residual_(grid%blk(b)%cond_phase(p)%source(1:ncond(p),i,j,k),  &
                                 grid%blk(b)%cond_phase(p)%dt(i,j,k),                 &
                                 grid%blk(b)%vol(i,j,k),                              &
                                 grid%blk(b)%cond_phase(p)%residual(1:ncond(p),i,j,k) )
          if (nf > 0) grid%blk(b)%cond_phase(p)%residual(frozen(1:nf,p),i,j,k) = 0._R8
      enddo ; enddo ; enddo
    enddo
    !$OMP END PARALLEL
    if (allocated(grid%cut)) call group_residual(grid, p, nf)

  end subroutine compute_residual_grouped


  !> On a mesh with cut-overlap boundaries: whether cell (i,j,k) of blk is left out of the per-cell residual, a
  !> retired cell or a member of a group
  logical function apart(blk, i, j, k)
    type(ICE_block_type), intent(in) :: blk
    integer(kind=I4),     intent(in) :: i, j, k
    apart = blk%cut_cls(i,j,k) == 2 .or. blk%cut_mate(1,i,j,k) /= 0
  end function apart


  !> The residual of each group, written into both members: the sum of the members' flux balances over the group's
  !> volume, plus the holder's source (the partner's, with the holder's gas, is the same), times the holder's dt (both
  !> members step alike). A retired cell is not updated: residual 0.
  subroutine group_residual(grid, p, nf)
    use ICE_Mod_Freeze, only: frozen
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p, nf
    integer(kind=I4) :: g, r, nc, hb, hi, hj, hk, mb, mi, mj, mk
    real(kind=R8)    :: res(ncond_max)

    nc = ncond(p)
    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(g, hb, hi, hj, hk, mb, mi, mj, mk, res) SCHEDULE(DYNAMIC, 16)
    do g = 1, grid%cut%ngroup
      hb = grid%cut%grp_hold(1,g) ; hi = grid%cut%grp_hold(2,g)
      hj = grid%cut%grp_hold(3,g) ; hk = grid%cut%grp_hold(4,g)
      mb = grid%cut%grp_mate(1,g) ; mi = grid%cut%grp_mate(2,g)
      mj = grid%cut%grp_mate(3,g) ; mk = grid%cut%grp_mate(4,g)
      res(1:nc) = ((grid%blk(hb)%cond_phase(p)%residual(1:nc,hi,hj,hk) + &
                    grid%blk(mb)%cond_phase(p)%residual(1:nc,mi,mj,mk))/grid%cut%grp_vol(g) + &
                   grid%blk(hb)%cond_phase(p)%source(1:nc,hi,hj,hk)) * grid%blk(hb)%cond_phase(p)%dt(hi,hj,hk)
      if (nf > 0) res(frozen(1:nf,p)) = 0._R8
      grid%blk(hb)%cond_phase(p)%residual(1:nc,hi,hj,hk) = res(1:nc)
      grid%blk(mb)%cond_phase(p)%residual(1:nc,mi,mj,mk) = res(1:nc)
    enddo
    !$OMP END PARALLEL DO
    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(r, hb, hi, hj, hk) SCHEDULE(DYNAMIC, 16)
    do r = 1, grid%cut%nret
      hb = grid%cut%ret(1,r) ; hi = grid%cut%ret(2,r) ; hj = grid%cut%ret(3,r) ; hk = grid%cut%ret(4,r)
      grid%blk(hb)%cond_phase(p)%residual(1:nc,hi,hj,hk) = 0._R8
    enddo
    !$OMP END PARALLEL DO

  end subroutine group_residual


  subroutine compute_residual_(source, dt, volume, residual)
    implicit none
    real(kind=R8), dimension(:), intent(in)    :: source
    real(kind=R8),               intent(in)    :: dt
    real(kind=R8),               intent(in)    :: volume
    real(kind=R8), dimension(:), intent(inout) :: residual

    residual = (residual/volume + source) * dt

  end subroutine compute_residual_


  !> What is in force on family p, added to the residual of the stage over the family's own dt, as its source is:
  !> what a coupler set (imports: births, absorptions, removals, in the family's conservative slots) and, in a steady
  !> run, the births of the mass ICE's own burning families generated (births_gen, birth packets [mass, momentum (3),
  !> energy, number] into slots 1:4, nbase-1 and nbase). The frozen slots stay zero. Neither is the family's source,
  !> so neither reaches the gas.
  subroutine add_births(grid, p)
    use ICE_Mod_Freeze, only: nfrozen, frozen
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in)  :: p
    integer(kind=I4) :: b, nf

    nf = 0
    if (allocated(nfrozen)) nf = nfrozen(p)
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      call add_cells(grid%blk(b)%cond_phase(p), grid%blk(b)%dim, allocated(grid%blk(b)%cut_cls), b)
    enddo
    if (allocated(grid%cut)) call add_groups()

  contains

    !> Adds what is in force on the cells of cp, the family's state in block bb of dimensions dims, times their dt;
    !> on a block of a mesh with cut-overlap boundaries (cut), not on a retired cell nor on a member of a group
    subroutine add_cells(cp, dims, cut, bb)
      type(ICE_cond_phase_type), intent(inout) :: cp
      integer(kind=I4),          intent(in)    :: dims(:)
      logical,                   intent(in)    :: cut
      integer(kind=I4),          intent(in)    :: bb
      integer(kind=I4) :: i, j, k, ien, inum
      real(kind=R8)    :: dt
      logical          :: ext, gen

      ext = allocated(cp%imports)
      gen = allocated(cp%births_gen)
      if (.not. (ext .or. gen)) return
      ! the slots of the energy and of the number
      ien  = nbase(p) - 1
      inum = nbase(p)
      !$OMP PARALLEL DO COLLAPSE (3) PRIVATE(dt) schedule(runtime)
      do k = 1, dims(3)
      do j = 1, dims(2)
      do i = 1, dims(1)
        if (cut) then
          if (apart(grid%blk(bb), i, j, k)) cycle
        end if
        dt = cp%dt(i,j,k)
        if (ext) cp%residual(:,i,j,k) = cp%residual(:,i,j,k) + cp%imports(:,i,j,k)*dt
        if (gen) then
          cp%residual(1:4,i,j,k)  = cp%residual(1:4,i,j,k)  + cp%births_gen(1:4,i,j,k)*dt
          cp%residual(ien,i,j,k)  = cp%residual(ien,i,j,k)  + cp%births_gen(5,i,j,k)*dt
          cp%residual(inum,i,j,k) = cp%residual(inum,i,j,k) + cp%births_gen(6,i,j,k)*dt
        endif
        if (nf > 0) cp%residual(frozen(1:nf,p),i,j,k) = 0._R8
      enddo ; enddo ; enddo
      !$OMP END PARALLEL DO
    end subroutine add_cells

    !> Each group's members gain the holder's imports (a coupler writes the group's through its holder) and the
    !> members' births_gen weighted by their volumes, per unit volume of the group, times the holder's dt
    subroutine add_groups()
      integer(kind=I4) :: g, hb, hi, hj, hk, mb, mi, mj, mk, ien, inum, nc
      real(kind=R8)    :: dt, add(ncond_max), bg(6), vh, vm
      logical          :: ext, gen

      nc   = ncond(p)
      ien  = nbase(p) - 1
      inum = nbase(p)
      do g = 1, grid%cut%ngroup
        hb = grid%cut%grp_hold(1,g) ; hi = grid%cut%grp_hold(2,g)
        hj = grid%cut%grp_hold(3,g) ; hk = grid%cut%grp_hold(4,g)
        mb = grid%cut%grp_mate(1,g) ; mi = grid%cut%grp_mate(2,g)
        mj = grid%cut%grp_mate(3,g) ; mk = grid%cut%grp_mate(4,g)
        ext = allocated(grid%blk(hb)%cond_phase(p)%imports)
        gen = allocated(grid%blk(hb)%cond_phase(p)%births_gen)
        if (.not. (ext .or. gen)) cycle
        dt  = grid%blk(hb)%cond_phase(p)%dt(hi,hj,hk)
        add = 0._R8
        if (ext) add(1:nc) = grid%blk(hb)%cond_phase(p)%imports(1:nc,hi,hj,hk)*dt
        if (gen) then
          vh = grid%blk(hb)%vol(hi,hj,hk)
          vm = grid%blk(mb)%vol(mi,mj,mk)
          bg = (vh*grid%blk(hb)%cond_phase(p)%births_gen(:,hi,hj,hk) + &
                vm*grid%blk(mb)%cond_phase(p)%births_gen(:,mi,mj,mk))/grid%cut%grp_vol(g)
          add(1:4)  = add(1:4)  + bg(1:4)*dt
          add(ien)  = add(ien)  + bg(5)*dt
          add(inum) = add(inum) + bg(6)*dt
        endif
        if (nf > 0) add(frozen(1:nf,p)) = 0._R8
        grid%blk(hb)%cond_phase(p)%residual(1:nc,hi,hj,hk) = &
          grid%blk(hb)%cond_phase(p)%residual(1:nc,hi,hj,hk) + add(1:nc)
        grid%blk(mb)%cond_phase(p)%residual(1:nc,mi,mj,mk) = &
          grid%blk(mb)%cond_phase(p)%residual(1:nc,mi,mj,mk) + add(1:nc)
      enddo
    end subroutine add_groups

  end subroutine add_births


end module ICE_Lib_Residual

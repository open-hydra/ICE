module ICE_Lib_Newstate
  use, intrinsic :: iso_fortran_env, only : I4 => int32, R8 => real64, int64, output_unit
  use ICE_Mod_MPI, only: is_local_block
  use ICE_Global_m
  use ICE_Advanced_Types_m

  implicit none
  private
  public :: state_copy, state_update, report_floored

  !> Update events whose density came out negative (cons_2_prim floors it; a cell counts once per stage of each
  !> iteration): this rank's count, root's last total written,
  !> and whether this rank wrote its first one
  integer(int64) :: n_floored = 0, floored_written = 0
  logical        :: floor_written = .false.

  !> The same events on a mesh with cut-overlap boundaries (one rank, Setup_Cut): the most negative density before the
  !> floor and its family, block and cell; per family the mass the floor added (kg), as the stages carry it into the
  !> solution (RK_stage, a floor's mass entering the later stages as their state does): at the iteration's start, so
  !> far, and this stage's
  logical                :: floor_cut = .false.
  real(R8)               :: floor_min = 0._R8
  integer(I4)            :: floor_at(5) = 0
  real(R8), allocatable  :: floor_add(:), floor_add0(:), floor_stage(:)

contains

  subroutine state_copy(grid)
    use ICE_Mod_ThreadGroups, only: n_tgroups, tg_first, tg_blocks, thread_group, cell_slice
    !$ use omp_lib, only: omp_get_thread_num
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4) :: b, p, i, j, k
    integer(kind=I4) :: n, tid, g, m, s, i1, j1, k1, i2, j2, k2

    !> Thread groups: each thread copies its slice of its group's blocks (no worksharing:
    !> this routine is orphaned, every thread of the caller's region runs it)
    if (n_tgroups > 1) then
      tid = 0
      !$ tid = omp_get_thread_num()
      call thread_group(tid, g, m, s)
      do n = tg_first(g), tg_first(g+1) - 1
        b = tg_blocks(n)
        call cell_slice(grid%blk(b)%dim, m, s, i1, j1, k1, i2, j2, k2)
        do p = 1, ngroups
        do k = k1, k2
        do j = merge(j1, 1, k == k1), merge(j2, grid%blk(b)%dim(2), k == k2)
        do i = merge(i1, 1, k == k1 .and. j == j1), merge(i2, grid%blk(b)%dim(1), k == k2 .and. j == j2)
            grid%blk(b)%cond_phase(p)%prim_old(:,i,j,k) = grid%blk(b)%cond_phase(p)%prim(:,i,j,k)
        enddo ; enddo ; enddo
        enddo
      enddo
      return
    end if

    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle
      do p = 1, ngroups
        !$omp do collapse(3) schedule(runtime)
        do k = 1, grid%blk(b)%dim(3)
        do j = 1, grid%blk(b)%dim(2)
        do i = 1, grid%blk(b)%dim(1)
          grid%blk(b)%cond_phase(p)%prim_old(:,i,j,k) = grid%blk(b)%cond_phase(p)%prim(:,i,j,k)
        end do ; enddo ; enddo
        !$omp end do nowait
      enddo
    enddo

  end subroutine state_copy


  subroutine state_update(grid, p, srk)
    use ICE_Config_Types_m, only: obj_condensed
    use ICE_Mod_ThreadGroups, only: n_tgroups, tg_first, tg_blocks, thread_group, cell_slice
    use ICE_Lib_RK,         only: RK_stage
    !$ use omp_lib, only: omp_get_thread_num
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4), intent(in)  :: p
    integer(kind=I4), intent(in)  :: srk
    integer(kind=I4) :: b, i, j, k
    integer(kind=I4) :: n, tid, g, m, s, i1, j1, k1, i2, j2, k2
    logical :: prim_status, floored, bad_state
    real(kind=R8) :: rho_pre, add(1)

    !> A mesh with cut-overlap boundaries: this stage's floor mass from zero, the iteration's start kept at its first
    if (allocated(grid%cut)) then
      floor_cut = .true.
      if (.not. allocated(floor_add)) then
        allocate(floor_add(ngroups), floor_add0(ngroups), floor_stage(ngroups))
        floor_add = 0._R8 ; floor_add0 = 0._R8 ; floor_stage = 0._R8
      end if
      if (srk == 1) floor_add0(p) = floor_add(p)
      floor_stage(p) = 0._R8
    end if

    bad_state = .false.
    !> Thread groups: each thread updates its slice of its group's blocks
    if (n_tgroups > 1) then
    !$OMP PARALLEL DEFAULT(NONE) PRIVATE(b,i,j,k,prim_status,floored,rho_pre,n, tid, g, m, s, i1, j1, k1, i2, j2, k2) &
    !$OMP SHARED(grid,p,srk,bad_state,obj_condensed,mat_of,tg_first,tg_blocks)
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
              if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
            end if
            call state_update_(grid%blk(b)%cond_phase(p)%prim(:,i,j,k),     &
                               grid%blk(b)%cond_phase(p)%prim_old(:,i,j,k), &
                               grid%blk(b)%cond_phase(p)%residual(:,i,j,k), &
                               srk, prim_status, floored, rho_pre, obj_condensed(mat_of(p)))
            if (floored) call note_floored(b, i, j, k, p, srk, rho_pre, grid%blk(b)%cond_phase(p)%prim(1,i,j,k), &
                                           grid%blk(b)%vol(i,j,k))
            if (.not. prim_status) then
              !$OMP CRITICAL (ICE_state_report)
              if (.not. bad_state) then                     !> dump the first failing cell only
                write(*,'(A,I4,A,3I4,A,I4)') " Error in block ", b, " cell ", i, j, k, " phase ", p
                write(*,*) grid%blk(b)%cond_phase(p)%prim_old(:,i,j,k)
                write(*,*) grid%blk(b)%cond_phase(p)%prim(:,i,j,k)
                write(*,*) grid%blk(b)%cond_phase(p)%residual(:,i,j,k)
                write(*,*) grid%blk(b)%cond_phase(p)%source(:,i,j,k)
              endif
              bad_state = .true.
              !$OMP END CRITICAL (ICE_state_report)
            endif
        enddo ; enddo ; enddo
      enddo
    !$OMP END PARALLEL
    else
    !$OMP PARALLEL DEFAULT(NONE) PRIVATE(b,i,j,k,prim_status,floored,rho_pre) &
    !$OMP SHARED(grid,p,srk,bad_state,obj_condensed,mat_of)
    do b = 1, grid%nb
      if (.not. is_local_block(b)) cycle

      !$OMP DO COLLAPSE (3) schedule(runtime)
      do k = 1, grid%blk(b)%dim(3)
      do j = 1, grid%blk(b)%dim(2)
      do i = 1, grid%blk(b)%dim(1)

        if (allocated(grid%blk(b)%cut_cls)) then
          if (grid%blk(b)%cut_cls(i,j,k) == 2) cycle
        end if
        call state_update_(grid%blk(b)%cond_phase(p)%prim(:,i,j,k),     &
                           grid%blk(b)%cond_phase(p)%prim_old(:,i,j,k), &
                           grid%blk(b)%cond_phase(p)%residual(:,i,j,k), &
                           srk, prim_status, floored, rho_pre, obj_condensed(mat_of(p)))
        if (floored) call note_floored(b, i, j, k, p, srk, rho_pre, grid%blk(b)%cond_phase(p)%prim(1,i,j,k), &
                                       grid%blk(b)%vol(i,j,k))

        if (.not. prim_status) then
          !$OMP CRITICAL (ICE_state_report)
          if (.not. bad_state) then                     !> dump the first failing cell only
            write(*,'(A,I4,A,3I4,A,I4)') " Error in block ", b, " cell ", i, j, k, " phase ", p
            write(*,*) grid%blk(b)%cond_phase(p)%prim_old(:,i,j,k)
            write(*,*) grid%blk(b)%cond_phase(p)%prim(:,i,j,k)
            write(*,*) grid%blk(b)%cond_phase(p)%residual(:,i,j,k)
            write(*,*) grid%blk(b)%cond_phase(p)%source(:,i,j,k)
          endif
          bad_state = .true.
          !$OMP END CRITICAL (ICE_state_report)
        endif

      end do ; end do ; end do
      !$OMP END DO nowait
    enddo
    !$OMP END PARALLEL
    end if
    if (bad_state) then
      write(*,'(A)') ' [ERROR] [ICE::state_update] invalid state after the update (NaN or infinity; a negative '// &
                     'density is floored before this check, counted and warned)'
      error stop 1
    endif
    !> A group's members, updated alike from equal states, hold the holder's state
    if (allocated(grid%cut)) call group_copy(grid, p)
    !> The floor's mass so far: the stage takes the iteration's start's and the last stage's as it takes their states
    if (allocated(grid%cut)) then
      add = RK_stage(srk, nrk, [floor_add(p)], [floor_add0(p)], [0._R8])
      floor_add(p) = add(1) + floor_stage(p)
    end if

  end subroutine state_update


  !> The other member of each group of family p takes the state of the group's holder
  subroutine group_copy(grid, p)
    implicit none
    type(ICE_domain_type), intent(inout) :: grid
    integer(kind=I4),      intent(in)    :: p
    integer(kind=I4) :: g, hb, hi, hj, hk, mb, mi, mj, mk

    do g = 1, grid%cut%ngroup
      hb = grid%cut%grp_hold(1,g) ; hi = grid%cut%grp_hold(2,g)
      hj = grid%cut%grp_hold(3,g) ; hk = grid%cut%grp_hold(4,g)
      mb = grid%cut%grp_mate(1,g) ; mi = grid%cut%grp_mate(2,g)
      mj = grid%cut%grp_mate(3,g) ; mk = grid%cut%grp_mate(4,g)
      grid%blk(mb)%cond_phase(p)%prim(:,mi,mj,mk) = grid%blk(hb)%cond_phase(p)%prim(:,hi,hj,hk)
    enddo

  end subroutine group_copy


  subroutine state_update_(prim, prim_old, residual, srk, prim_status, floored, rho_pre, mat)
    use ICE_Lib_RK,    only: RK_stage
    use ICE_Lib_Model
    use ICE_Config_Types_m, only: condensed_phase_t
    implicit none
    real(kind=R8), dimension(:), intent(inout) :: prim
    real(kind=R8), dimension(:), intent(in)    :: prim_old, residual
    integer(kind=I4),            intent(in)    :: srk
    logical,                     intent(out)   :: prim_status
    logical,                     intent(out)   :: floored
    real(kind=R8),               intent(out)   :: rho_pre
    type(condensed_phase_t),     intent(in)    :: mat

    real(kind=R8), dimension(size(prim)) :: cons, cons_old

    cons_old    = prim_2_cons(prim_old, mat)
    cons        = prim_2_cons(prim, mat)
    cons        = RK_stage(srk, nrk, cons, cons_old, residual)
    floored     = cons(1) < 0._R8      ! floored by cons_2_prim: counted, not stopped
    rho_pre     = cons(1)
    prim        = cons_2_prim(cons, mat)
    prim_status = check_prim(prim)

  end subroutine state_update_


  !> A cell whose density came out of its update negative: counted; this rank's first one written and flushed at once,
  !> so that a run that then stops has it. On a mesh with cut-overlap boundaries also the density before the floor,
  !> rho_pre, against the most negative one, and the mass the floor added, (rho_post - rho_pre) vol. Called from both
  !> update paths, inside their parallel regions.
  subroutine note_floored(b, i, j, k, p, srk, rho_pre, rho_post, vol)
    use ICE_Config_Types_m, only: obj_sim_param, obj_multigrid
    implicit none
    integer(kind=I4), intent(in) :: b, i, j, k, p, srk
    real(kind=R8),    intent(in) :: rho_pre, rho_post, vol
    !$OMP ATOMIC UPDATE
    n_floored = n_floored + 1_int64
    !$OMP CRITICAL (ICE_floor_report)
    if (.not. floor_written) then
      write(*,'(A,I0,A,I0,A,3(1X,I0),A,I0,A,I0,A,I0)') ' [WARNING] [ICE::state_update] negative density after the '// &
        'update, floored: family ', p, ', block ', b, ', cell', i, j, k, ', stage ', srk, ', level ', &
        obj_multigrid%MG_level, ', iteration ', obj_sim_param%iter_general
      flush(output_unit)
      floor_written = .true.
    end if
    if (floor_cut) then
      if (rho_pre < floor_min) then
        floor_min = rho_pre
        floor_at  = [p, b, i, j, k]
      end if
      floor_stage(p) = floor_stage(p) + (rho_post - rho_pre) * vol
    end if
    !$OMP END CRITICAL (ICE_floor_report)
  end subroutine note_floored


  !> The negative densities floored after an update, summed over the ranks (collective: every rank calls it):
  !> update events, a cell counting once per stage of each iteration. At the shell cadence a line when the total
  !> grew since the last one (it shows in hydra, which never runs ICE's end of run); at the end, when not zero.
  !> On a mesh with cut-overlap boundaries each such line is followed by the most negative density before the floor,
  !> where, and the mass the floor added, flushed (a cut-overlap run has one rank, so this rank's are the run's).
  !> A restarted run counts from the restart (as report_400_inflow).
  subroutine report_floored(final)
    use ICE_Mod_MPI, only: mpi_is_root, mpi_reduce_sum_r8_array
    implicit none
    logical, intent(in) :: final
    real(R8) :: total(1)
    total(1) = real(n_floored, R8)
    call mpi_reduce_sum_r8_array(total, 1)
    if (.not. mpi_is_root) return
    if (final .and. total(1) > 0._R8) then
      write(*,'(A,I0)') ' [WARNING] [ICE::state_update] negative densities floored after an update over the run: ', &
        nint(total(1), int64)
      call report_floor_cut('over the run')
    else if (.not. final .and. nint(total(1), int64) > floored_written) then
      floored_written = nint(total(1), int64)
      write(*,'(A,I0)') ' [WARNING] [ICE::state_update] negative densities floored after an update so far: ', &
        floored_written
      call report_floor_cut('so far')
    end if
  end subroutine report_floored


  !> report_floored's line on a mesh with cut-overlap boundaries, `when` 'so far' or 'over the run'
  subroutine report_floor_cut(when)
    implicit none
    character(len=*), intent(in) :: when
    if (.not. floor_cut) return
    write(*,'(A,ES12.5,A,I0,A,I0,A,3(1X,I0),A,ES23.15,A)') ' [WARNING] [ICE::state_update] cut-overlap mesh, '// &
      when//': most negative density before the floor ', floor_min, ' kg/m3 (family ', floor_at(1), ', block ', &
      floor_at(2), ', cell', floor_at(3:5), '), mass the floor added ', sum(floor_add), ' kg'
    flush(output_unit)
  end subroutine report_floor_cut


end module ICE_Lib_Newstate

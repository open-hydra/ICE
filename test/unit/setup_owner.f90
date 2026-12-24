!> ICE%setup with a host program's partition, owner(b) = the rank of block b, read from ICE_TEST_OWNER (one rank per
!> block, in block order); run on 2 ranks in a case folder by test/fast/setup-owner/run.sh. After the set-up, on every
!> rank:
!>   C1  block_owner is the map;
!>   C2  local_block_ids lists, in block order, the blocks the map gives this rank;
!>   C3  a block has a thread group exactly when the map gives it to this rank: the map reached the first partition,
!>       which the thread groups take;
!>   C4  the map differs from ICE's own partition (lpt_assign on the cell counts) on some block, or C1-C3 prove nothing.
!> Then the run input.ini asks for, as ICE's program makes it: run.sh compares its field with ICE's own on one rank.
program setup_owner
#if defined (_OPENMP)
  use omp_lib
#endif
  use ICE_Advanced_Types_m,  only: ICE_simulation_type
  use ICE_Config_Types_m,    only: obj_sim_param
  use ICE_Procedures_m,      only: ICE_type
  use ICE_Mod_MPI,           only: mpi_init_env, mpi_finalize_env, mpi_rank_, mpi_size_, mpi_is_root, block_owner, &
                                   local_block_ids, n_local_blocks, lpt_assign, mpi_allreduce_max_r8
  use ICE_Mod_ThreadGroups,  only: tgroup_of_block
  use ICE_Mod_GhostExchange, only: cleanup_ghost_schedule
  implicit none
  type(ICE_type)            :: ICE
  type(ICE_simulation_type) :: sim
  integer, allocatable      :: owner(:), lpt(:), load(:), cells(:)
  character(len=512)        :: text
  integer                   :: nb, b, n, status, nfail
  real(8)                   :: worst

  call mpi_init_env()
#if defined (_OPENMP)
  obj_sim_param%nthreads = OMP_GET_MAX_THREADS()
#else
  obj_sim_param%nthreads = 1
#endif
  if (mpi_is_root) write(*,'(A,I0)') ' [setup-owner] MPI ranks = ', mpi_size_

  call get_environment_variable('ICE_TEST_OWNER', text, status=status)
  if (status /= 0) error stop ' [setup-owner] ICE_TEST_OWNER is not set'
  n = 0
  do b = 1, len_trim(text)
    if (text(b:b) /= ' ' .and. (b == 1 .or. text(max(b-1,1):max(b-1,1)) == ' ')) n = n + 1
  end do
  allocate(owner(n))
  read(text, *) owner

  call ICE%setup(sim, owner=owner)

  nb = sim%domain(1)%nb
  nfail = 0
  if (mpi_size_ /= 2) then
    write(*,'(A,I0)') ' [setup-owner] FAIL: 2 ranks expected, the run has ', mpi_size_
    nfail = nfail + 1
  end if
  do b = 1, nb
    if (block_owner(b) /= owner(b)) then
      write(*,'(A,I0,A,I0,A,I0,A,I0)') ' [setup-owner] FAIL C1 rank ', mpi_rank_, ': block ', b, ' on rank ', &
        block_owner(b), ', the map gives ', owner(b)
      nfail = nfail + 1
    end if
  end do
  if (n_local_blocks /= count(owner == mpi_rank_)) then
    write(*,'(A,I0,A,I0,A,I0)') ' [setup-owner] FAIL C2 rank ', mpi_rank_, ': ', n_local_blocks, &
      ' local blocks, the map gives ', count(owner == mpi_rank_)
    nfail = nfail + 1
  else if (any(local_block_ids /= pack([(b, b = 1, nb)], owner == mpi_rank_))) then
    write(*,'(A,I0,A)') ' [setup-owner] FAIL C2 rank ', mpi_rank_, ': local_block_ids are not the map''s blocks'
    nfail = nfail + 1
  end if
  do b = 1, nb
    if ((tgroup_of_block(b) >= 0) .neqv. (owner(b) == mpi_rank_)) then
      write(*,'(A,I0,A,I0,A,I0,A,I0)') ' [setup-owner] FAIL C3 rank ', mpi_rank_, ': block ', b, ' thread group ', &
        tgroup_of_block(b), ', the map gives rank ', owner(b)
      nfail = nfail + 1
    end if
  end do
  allocate(cells(nb), lpt(nb), load(0:mpi_size_-1))
  cells = [(product(sim%domain(1)%blk(b)%dim), b = 1, nb)]
  call lpt_assign(nb, cells, mpi_size_, lpt, load)
  if (all(lpt == owner)) then
    write(*,'(A)') ' [setup-owner] FAIL C4: the map is ICE''s own partition, the checks prove nothing'
    nfail = nfail + 1
  end if
  call mpi_allreduce_max_r8(real(nfail, 8), worst)
  if (worst > 0._8) then
    if (mpi_is_root) write(*,'(A)') ' [setup-owner] FAIL'
    call cleanup_ghost_schedule()
    call mpi_finalize_env()
    error stop 1
  end if
  if (mpi_is_root) write(*,'(A)') ' [setup-owner] PASS: C1-C4'

  obj_sim_param%TODO = 1
  do while (obj_sim_param%TODO <= 2)
    call ICE%solve(sim, Dummy_Function)
    if (obj_sim_param%TODO <= 2) call ICE%postprocess(sim)
  end do
  call ICE%postprocess(sim)
  call cleanup_ghost_schedule()
  call mpi_finalize_env()

contains

  subroutine Dummy_Function
  end subroutine Dummy_Function

end program setup_owner

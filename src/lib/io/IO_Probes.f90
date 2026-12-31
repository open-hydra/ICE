module ICE_IO_Probes
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use ICE_Parameters_m
  use ICE_Base_Types_m,     only: ICE_vector_3D_type
  use ICE_Config_Types_m,   only: obj_io_probes, obj_sim_param
  use ICE_Advanced_Types_m, only: ICE_domain_type
  use ICE_IO_Rows,          only: ICE_rows_type, Rows_Start, Row_Done, Rows_Close

  implicit none
  private
  public :: Setup_Probes, Write_Probes_Data, Close_Probes, Restart_Probes, Drop_Probe_Rows, Drop_Rows_After

  type :: real_ptr
    real(R8), pointer :: p => null()
  end type real_ptr

  type :: obj_probe
    character(len=clen)               :: name   !< its section
    character(len=llen)               :: file   !< OUTPUT/<name>.txt
    type(ICE_vector_3D_type)          :: location
    integer, dimension(4)             :: ilocation
    integer                           :: nvar
    character(len=clen), allocatable  :: names(:)
    integer, allocatable              :: family(:), column(:)   !< where each variable is in prim
    logical, allocatable              :: is_ts(:)               !< the surface temperature of its family
    real(R8), allocatable             :: ts(:)                  !< its value at the row's state
    type(real_ptr), allocatable       :: variables(:)
    real(R8)                          :: dtime
    integer                           :: ntime = 1   !< next multiple of dtime with a time-based row
    integer                           :: diter
    integer                           :: unit
    type(ICE_rows_type)               :: rows        !< what is written of its file
  contains
    private
    procedure, pass(self) :: Place
  end type obj_probe

  integer, public :: nprobes = 0
  type(obj_probe), allocatable, target :: probe(:)

contains


  subroutine Setup_Probes(domain)
    use ICE_Config_Types_m, only: obj_io_probes, obj_sim_param
    use IR_Precision,       only: str
    use strings,            only: parse
    use ICE_Mod_MPI,        only: mpi_abort_all
#ifdef USE_MPI
    use ICE_Mod_MPI, only: is_local_block
#endif
    implicit none
    type(ICE_domain_type), intent(in) :: domain
    integer             :: i, ii, error
    character(len=clen), allocatable :: string(:)

    if (.not. allocated(obj_io_probes)) return
    nprobes = size(obj_io_probes)
    if (nprobes == 0) return
    allocate(probe(1:nprobes))

    do i = 1, nprobes

      ! The key names the probe's section, and the section names the file. The
      ! path is built apart: the key holds clen characters.
      probe(i)%name = obj_io_probes(i)%file
      probe(i)%file = 'OUTPUT/'//trim(probe(i)%name)//'.txt'

      ! As many names as the key holds: parse (ORION) fills its array with no
      ! check of its size.
      if (allocated(string)) deallocate(string)
      allocate(string(max(1, Count_Words(obj_io_probes(i)%varnames))))
      string = ''
      probe(i)%nvar = 0
      call parse(obj_io_probes(i)%varnames, ' ', string)
      do ii = 1, size(string)
        if (trim(string(ii)) /= '') probe(i)%nvar = probe(i)%nvar + 1
      end do
      allocate(probe(i)%names(1:probe(i)%nvar))
      do ii = 1, probe(i)%nvar
        probe(i)%names(ii) = trim(string(ii))
      end do

      probe(i)%dtime = obj_io_probes(i)%dtime
      probe(i)%diter = obj_io_probes(i)%diter

      probe(i)%location%c = obj_io_probes(i)%loc
      probe(i)%ilocation  = obj_io_probes(i)%iloc

      if (sum(obj_io_probes(i)%iloc) == 0) then
        call probe(i)%Place(domain)
      else
        call Check_Index(probe(i), domain)
      end if

      ! Every rank holds the whole domain and the same input, so every rank
      ! takes the names and stops on the same error.
      call Resolve_Variables(probe(i))

#ifdef USE_MPI
      if (.not. is_local_block(probe(i)%ilocation(1))) cycle
#endif

      call Assign_Variables(probe(i), domain)

      ! A restart appends to the probe file, creating it if missing (a probe
      ! added, a file moved away); a new run replaces it. Only the rank that
      ! owns the probe gets here, so a failure aborts all ranks.
      if (.not. obj_sim_param%newrun) then
        open(newunit=probe(i)%unit, file=trim(probe(i)%file), &
             status='UNKNOWN', position='APPEND', action='WRITE', iostat=error)
      else
        open(newunit=probe(i)%unit, file=trim(probe(i)%file), &
             status='REPLACE', iostat=error)
      end if
      if (error /= 0) call mpi_abort_all('cannot open probe file '//trim(probe(i)%file))
      call Rows_Start(probe(i)%rows, probe(i)%file, fresh=obj_sim_param%newrun)

    end do

  end subroutine Setup_Probes


  !> An index-position names a cell of the mesh: a block of the domain and
  !> i, j, k inside it (ghost cells excluded).
  subroutine Check_Index(probe, domain)
    implicit none
    type(obj_probe),       intent(in) :: probe
    type(ICE_domain_type), intent(in) :: domain
    integer :: b

    b = probe%ilocation(1)
    if (b >= 1 .and. b <= domain%nb) then
      if (all(probe%ilocation(2:4) >= 1 .and. probe%ilocation(2:4) <= domain%blk(b)%dim)) return
    end if
    write(*,'(A,4(1X,I0),A,I0,A)') ' [ERROR] [ICE::Setup_Probes] probe '//trim(probe%name)//': index-position', &
      probe%ilocation, ' is not a cell of the mesh (block 1..', domain%nb, ', i j k inside the block)'
    error stop 1
  end subroutine Check_Index


  !> Each variable name to its family and its column of prim. A family p
  !> answers to the names of the solution files, rho_p<p>, u_p<p>, v_p<p>,
  !> w_p<p>, T_p<p>, n_p<p>, P_p<p> (IG), P11_p<p> P12_p<p> P13_p<p> P22_p<p>
  !> P23_p<p> P33_p<p> (AG), f_p<p>, chi_p<p> (solidifying), to Ts_p<p>, the
  !> surface temperature of its drops (no column: computed when a row is
  !> written), and to the same names without the p (rho_<p>, ...). Any other
  !> name stops the run.
  subroutine Resolve_Variables(probe)
    use IR_Precision, only: str
    use ICE_Global_m, only: ngroups, ncond, nbase, solid_of
    use ICE_Config_Types_m, only: obj_time_scheme
    implicit none
    type(obj_probe),  intent(inout) :: probe
    character(len=3), parameter :: base(8) = ['rho', 'u  ', 'v  ', 'w  ', 'T  ', 'n  ', 'f  ', 'chi']
    character(len=3), parameter :: tensor(6) = ['P11', 'P12', 'P13', 'P22', 'P23', 'P33']   ! prim 5..10 (AG)
    integer :: v, p, q, col(8)

    allocate(probe%family(probe%nvar), probe%column(probe%nvar), probe%is_ts(probe%nvar), probe%ts(probe%nvar))
    probe%family = 0
    probe%column = 0
    probe%is_ts  = .false.
    probe%ts     = 0._R8

    do v = 1, probe%nvar
      do p = 1, ngroups
        col = [1, 2, 3, 4, nbase(p)-1, nbase(p), nbase(p)+1, ncond(p)]
        do q = 1, merge(8, 6, solid_of(p))
          if (probe%names(v) == trim(base(q))//'_p'//trim(str(.true.,p)) .or. &
              probe%names(v) == trim(base(q))//'_'//trim(str(.true.,p))) then
            probe%family(v) = p
            probe%column(v) = col(q)
          end if
        end do
        select case (trim(obj_time_scheme%model(p)))      ! the pressures, as IO_Solution names them (prim 5..)
        case ('IG')
          if (probe%names(v) == 'P_p'//trim(str(.true.,p)) .or. probe%names(v) == 'P_'//trim(str(.true.,p))) then
            probe%family(v) = p
            probe%column(v) = 5
          end if
        case ('AG')
          do q = 1, 6
            if (probe%names(v) == tensor(q)//'_p'//trim(str(.true.,p)) .or. &
                probe%names(v) == tensor(q)//'_'//trim(str(.true.,p))) then
              probe%family(v) = p
              probe%column(v) = 4 + q
            end if
          end do
        end select
        if (probe%names(v) == 'Ts_p'//trim(str(.true.,p)) .or. probe%names(v) == 'Ts_'//trim(str(.true.,p))) then
          probe%family(v) = p
          probe%is_ts(v)  = .true.
        end if
      end do
      if (probe%family(v) == 0) then
        write(*,'(A)') ' [ERROR] [ICE::Setup_Probes] probe '//trim(probe%name)//': unknown variable "'// &
          trim(probe%names(v))//'"'
        write(*,'(A,I0)') '   accepted: rho_p<n> u_p<n> v_p<n> w_p<n> T_p<n> n_p<n> Ts_p<n>, P_p<n> for an IG family, '// &
          'P11_p<n> P12_p<n> P13_p<n> P22_p<n> P23_p<n> P33_p<n> for an AG family, f_p<n> chi_p<n> for a '// &
          'solidifying family, or the same without the p, for a family n = 1..', ngroups
        error stop 1
      end if
    end do

  end subroutine Resolve_Variables


  !> The words of a list separated by blanks or tabs, at least as many as
  !> parse (ORION) makes of it: parse joins words (over a deleted control
  !> character, a blank after a backslash), never splits one.
  pure integer function Count_Words(text) result(n)
    implicit none
    character(len=*), intent(in) :: text
    integer :: c
    logical :: inword

    n = 0
    inword = .false.
    do c = 1, len_trim(text)
      if (text(c:c) == ' ' .or. text(c:c) == achar(9)) then
        inword = .false.
      else if (.not. inword) then
        n = n + 1
        inword = .true.
      end if
    end do
  end function Count_Words


  !> The cell of a probe given by position: the one whose centre, the mean of
  !> its eight nodes, is nearest, over the cells of every block (every rank
  !> holds the whole domain, so every rank finds the same cell); of two at the
  !> same distance, the first in block, k, j, i order.
  subroutine Place(self, domain)
    implicit none
    class(obj_probe),                  intent(inout) :: self
    type(ICE_domain_type), intent(in)                :: domain
    integer :: i, j, k, b
    real(R8) :: d0, d, centre(3)

    d0 = huge(1._R8)
    do b = 1, domain%nb
      do k = 1, domain%blk(b)%dim(3)
      do j = 1, domain%blk(b)%dim(2)
      do i = 1, domain%blk(b)%dim(1)
        centre = 0.125_R8 * (domain%blk(b)%node(i-1,j-1,k-1)%c + domain%blk(b)%node(i,j-1,k-1)%c + &
                             domain%blk(b)%node(i-1,j  ,k-1)%c + domain%blk(b)%node(i,j  ,k-1)%c + &
                             domain%blk(b)%node(i-1,j-1,k  )%c + domain%blk(b)%node(i,j-1,k  )%c + &
                             domain%blk(b)%node(i-1,j  ,k  )%c + domain%blk(b)%node(i,j  ,k  )%c)
        d = norm2(self%location%c - centre)
        if (d < d0) then
          d0 = d
          self%ilocation = [b, i, j, k]
        end if
      end do; end do; end do
    end do

  end subroutine Place


  subroutine Assign_Variables(probe, domain)
    implicit none
    type(obj_probe),       intent(inout), target :: probe
    type(ICE_domain_type), intent(in),    target :: domain
    integer :: v, b, i, j, k

    b = probe%ilocation(1)
    i = probe%ilocation(2)
    j = probe%ilocation(3)
    k = probe%ilocation(4)

    allocate(probe%variables(1:probe%nvar))

    do v = 1, probe%nvar
      if (probe%is_ts(v)) then
        probe%variables(v)%p => probe%ts(v)
      else
        probe%variables(v)%p => domain%blk(b)%cond_phase(probe%family(v))%prim(probe%column(v),i,j,k)
      end if
    end do

  end subroutine Assign_Variables


  !> The time counter of the time-based rows at a restart. Write_Probes_Data
  !> writes a time-based row when time >= dtime*ntime and then takes for ntime
  !> the first multiple of dtime that the time has not reached (Next_Time_Row),
  !> so the rows fall on the multiples of dtime, from the first (ntime starts
  !> at 1), and ntime is a function of the time. A restart that goes on in time
  !> (resume) takes the ntime of its time, that of the uninterrupted run;
  !> otherwise, and in a steady run (time < 0), the rows start again from the
  !> first.
  subroutine Restart_Probes(time, resume)
    implicit none
    real(R8), intent(in) :: time
    logical,  intent(in) :: resume
    integer :: i

    do i = 1, nprobes
      probe(i)%ntime = 1
      if (.not. resume .or. time < 0._R8) cycle
      call Next_Time_Row(probe(i), time)
    end do

  end subroutine Restart_Probes


  !> The first multiple of dtime that time has not reached, for ntime, computed
  !> with the product that Write_Probes_Data compares so that an exact multiple
  !> counts as reached. A count that would not fit an integer leaves ntime as
  !> it is.
  subroutine Next_Time_Row(probe, time)
    implicit none
    type(obj_probe), intent(inout) :: probe
    real(R8),        intent(in)    :: time

    if (time / probe%dtime >= 0.5_R8 * real(huge(1), R8)) return
    probe%ntime = max(probe%ntime, int(time / probe%dtime) - 1)
    do while (time >= probe%dtime * probe%ntime)
      probe%ntime = probe%ntime + 1
    end do

  end subroutine Next_Time_Row


  !> At a restart, the rows of the probe files written after its solution
  !> (Drop_Rows_After: the first value of a row, an iteration or a time, against
  !> last), each file on the rank that owns its probe: closed, cut, and opened
  !> again at its end, as Setup_Probes opens it.
  subroutine Drop_Probe_Rows(last, times)
    use ICE_Mod_MPI, only: mpi_abort_all
#ifdef USE_MPI
    use ICE_Mod_MPI, only: is_local_block
#endif
    implicit none
    real(R8), intent(in) :: last
    logical,  intent(in) :: times
    integer :: i, error

    do i = 1, nprobes
#ifdef USE_MPI
      if (.not. is_local_block(probe(i)%ilocation(1))) cycle
#endif
      close(probe(i)%unit)
      call Drop_Rows_After(trim(probe(i)%file), 1 + probe(i)%nvar, 1, last, times)
      open(newunit=probe(i)%unit, file=trim(probe(i)%file), &
           status='UNKNOWN', position='APPEND', action='WRITE', iostat=error)
      if (error /= 0) call mpi_abort_all('cannot open probe file '//trim(probe(i)%file))
      call Rows_Start(probe(i)%rows, probe(i)%file, fresh=.false.)
    end do

  end subroutine Drop_Probe_Rows


  !> Drop the rows of a history file written after the solution a restart
  !> reads, which the restart writes again. A row holds ncol values and starts
  !> a line; written list-directed it may take more than one line, so the values
  !> are counted to find where each row starts. Value col of a row places it: a
  !> time (written with a decimal point or an exponent) when times, else an
  !> iteration; a row whose value is of the other kind is not compared (the
  !> iteration rows and the time rows of a probe). The first row greater than
  !> last that follows the last row not greater than last is dropped, with
  !> every row after it: in a file written by several runs whose count started
  !> again (restarts from solutions without the counters), the rows before the
  !> last one not later than the solution stay. A last row with fewer than ncol
  !> values (a file cut in the middle of a row) is dropped too, and a line that
  !> starts with '#' is kept and holds no values. The file is truncated and ends
  !> with a newline (End_With_Newline); a missing file is left alone.
  subroutine Drop_Rows_After(file, ncol, col, last, times)
    implicit none
    character(len=*), intent(in) :: file
    integer,          intent(in) :: ncol, col
    real(R8),         intent(in) :: last
    logical,          intent(in) :: times
    character(len=32768) :: line
    integer  :: unit, ios, nkeep, nrow, nval, ncut, k1, k2
    real(R8) :: v

    open(newunit=unit, file=file, status='OLD', action='READWRITE', iostat=ios)
    if (ios /= 0) return
    nkeep = 0      ! lines kept
    nrow  = 0      ! lines kept before the row being read
    nval  = 0      ! values counted
    ncut  = -1     ! lines before the first later row after the last row not later (-1: none)
    do
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (len_trim(line) > 0) then
        if (line(verify(line, ' '):verify(line, ' ')) == '#') then
          nkeep = nkeep + 1
          cycle
        end if
        if (mod(nval, ncol) == 0) nrow = nkeep
      end if
      ! The blank-separated values of the line, line(k1:k2)
      k2 = 0
      do
        k1 = verify(line(k2+1:), ' ')
        if (k1 == 0) exit
        k1 = k2 + k1
        k2 = k1 + scan(line(k1:), ' ') - 2
        if (k2 < k1) k2 = len(line)
        nval = nval + 1
        if (mod(nval - 1, ncol) + 1 == col .and. ((scan(line(k1:k2), '.eEdD') > 0) .eqv. times)) then
          read(line(k1:k2), *, iostat=ios) v
          if (ios == 0) then
            if (v <= last) then
              ncut = -1
            else if (ncut < 0) then
              ncut = nrow
            end if
          end if
        end if
        if (k2 >= len(line)) exit
      end do
      nkeep = nkeep + 1
    end do
    ! A last row cut short goes from its first line, and the rows from the first later one
    if (mod(nval, ncol) /= 0) nkeep = nrow
    if (ncut >= 0) nkeep = min(nkeep, ncut)
    rewind(unit)
    do k1 = 1, nkeep
      read(unit, '(A)', iostat=ios) line
      if (ios /= 0) exit
    end do
    endfile(unit)
    close(unit)
    call End_With_Newline(file)

  end subroutine Drop_Rows_After


  !> End a file with a newline if its last line has none: the rows a restart
  !> appends would go on that line. Read and written as a stream of bytes.
  subroutine End_With_Newline(file)
    use iso_fortran_env, only: int64
    implicit none
    character(len=*), intent(in) :: file
    integer        :: unit, ios
    integer(int64) :: nbytes
    character      :: last

    open(newunit=unit, file=file, access='STREAM', form='UNFORMATTED', status='OLD', action='READWRITE', iostat=ios)
    if (ios /= 0) return
    inquire(unit=unit, size=nbytes)
    if (nbytes > 0) then
      read(unit, pos=nbytes, iostat=ios) last
      if (ios == 0 .and. last /= new_line('a')) write(unit, pos=nbytes+1, iostat=ios) new_line('a')
    end if
    close(unit)

  end subroutine End_With_Newline


  !> The probe rows due at this iteration, each passed to the file system when
  !> it is written: a run stopped before its end (killed, at the time limit of
  !> a queue) keeps every row it wrote, which the buffer of the unit would lose.
  !> A row that cannot be written is lost with a warning (Row_Done).
  subroutine Write_Probes_Data(iter, time, domain)
#ifdef USE_MPI
    use ICE_Mod_MPI, only: is_local_block
#endif
    implicit none
    integer, intent(in) :: iter
    real(R8), intent(in) :: time
    type(ICE_domain_type), intent(in) :: domain
    integer :: i, v, ios

    do i = 1, nprobes
#ifdef USE_MPI
      if (.not. is_local_block(probe(i)%ilocation(1))) cycle
#endif
      if (mod(iter, probe(i)%diter) == 0 .or. time >= probe(i)%dtime * probe(i)%ntime) &
        call Surface_Temperatures(probe(i), domain)
      if (mod(iter, probe(i)%diter) == 0) then
        write(probe(i)%unit,*,iostat=ios) iter, (probe(i)%variables(v)%p, v=1,probe(i)%nvar)
        call Row_Done(probe(i)%rows, probe(i)%unit, probe(i)%file, ios)
      end if
      ! A time row at the first step at or past each multiple of dtime, at a step
      ! that writes an iteration row too, one row for a step past several
      if (time >= probe(i)%dtime * probe(i)%ntime) then
        write(probe(i)%unit,*,iostat=ios) time, (probe(i)%variables(v)%p, v=1,probe(i)%nvar)
        call Row_Done(probe(i)%rows, probe(i)%unit, probe(i)%file, ios)
        call Next_Time_Row(probe(i), time)
      end if
    end do

  end subroutine Write_Probes_Data


  !> The surface temperature of each Ts variable at the probe's cell, as the source forms it (cell_surface): in a
  !> run without the gas arrays (uncoupled), the mean temperature.
  subroutine Surface_Temperatures(probe, domain)
    use ICE_Global_m,       only: mat_of, nbase
    use ICE_Config_Types_m, only: obj_condensed
    use ICE_Mod_Sources,    only: cell_surface
    implicit none
    type(obj_probe),       intent(inout) :: probe
    type(ICE_domain_type), intent(in)    :: domain
    real(R8) :: rho_mat, Rp, Re, Ma, Pr, Nu, TB
    logical  :: boiling
    integer  :: v, p, b, i, j, k

    b = probe%ilocation(1); i = probe%ilocation(2); j = probe%ilocation(3); k = probe%ilocation(4)
    do v = 1, probe%nvar
      if (.not. probe%is_ts(v)) cycle
      p = probe%family(v)
      if (obj_sim_param%owcoupled .or. obj_sim_param%twcoupled) then
        call cell_surface(domain%blk(b)%cond_phase(p)%prim(:,i,j,k), domain%blk(b)%gas_phase%prim(:,i,j,k), &
                          domain%blk(b)%gas_phase%R(i,j,k), domain%blk(b)%gas_phase%gam(i,j,k),             &
                          domain%blk(b)%gas_phase%k(i,j,k), domain%blk(b)%gas_phase%mu(i,j,k),              &
                          domain%blk(b)%gas_phase%x(mat_of(p),i,j,k),                                       &
                          obj_condensed(mat_of(p)), nbase(p), rho_mat, Rp, Re, Ma, Pr, Nu, probe%ts(v), &
                          TB, boiling)
      else
        probe%ts(v) = domain%blk(b)%cond_phase(p)%prim(nbase(p)-1,i,j,k)
      end if
    end do

  end subroutine Surface_Temperatures


  !> Close the probe files at the end of the run, each on the rank that owns
  !> its probe, before MPI is finalized: a unit left open is closed by the
  !> run-time library only when the process ends.
  subroutine Close_Probes()
#ifdef USE_MPI
    use ICE_Mod_MPI, only: is_local_block
#endif
    implicit none
    integer :: i

    do i = 1, nprobes
#ifdef USE_MPI
      if (.not. is_local_block(probe(i)%ilocation(1))) cycle
#endif
      call Rows_Close(probe(i)%rows, probe(i)%unit, probe(i)%file)
    end do

  end subroutine Close_Probes


end module ICE_IO_Probes

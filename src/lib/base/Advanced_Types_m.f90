module ICE_Advanced_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64, I8 => int64
  use ICE_Base_Types_m
  use ICE_Parameters_m
  use ICE_Series_Data_m
  use lib_orion_data, only: ORION_data

  implicit none

  !! ------------------------------------------------------
  !! FUNDAMENTAL TYPES
  !! ------------------------------------------------------
  type :: block_type
    integer                                        :: dim(3)   ! Cells in i-j-k (ghost excluded)
    real(R8),                          allocatable :: vol(:,:,:)
    type(ICE_vector_3D_type),          allocatable :: node(:,:,:)
    type(ICE_tensor_3D_type),          allocatable :: M(:,:,:)
    type(ICE_vector_3D_type),          allocatable :: dl(:,:,:)
    type(ICE_d_metrics_type)                       :: dir(3)
    ! A periodic sector (200 on the k faces of a 3-D block, ICE_Mod_Sector): its angle about x, 0 otherwise, and the
    ! azimuths of its cells (ghosts across k included) and of its k faces
    real(R8)                                       :: sang = 0._R8
    real(R8),                          allocatable :: thc(:,:,:), thf(:,:,:)
  end type block_type

  type :: bc_type
    integer  :: i, j, k, b, f                          ! Location in grid
    integer  :: type                                    ! BC type: ATLAS code (see ICE_IO_BC)
    integer  :: bs, is, js, ks, fs, d11, d12, d21, d22 ! Connection specs
    integer  :: partner = 0                             ! Connection: record of the same face seen from the other block
    logical  :: owner = .false.                         ! Connection: of the face's two records, the owner (Pair_Connections)
    integer  :: cf = 0                                  ! Connection: the face's number among its family's (Pair_Connections)
    real(R8) :: turn = 0._R8                            ! Connection: the turn about x of the cell across into the ghost,
                                                        !  and of the partner's flux into this face (a sector's ends)
    integer               :: ni(2) = 0                 ! Chimera: donors per ghost layer
    integer,  allocatable :: donorID(:,:)               ! Chimera: (donor, [b i j k]), layer 1 then 2
    real(R8), allocatable :: volume_fraction(:)         ! Chimera: donor weights, sum to 1 per layer
    type(ICE_tensor_3D_type) :: Mg(2)                  ! Ghost cell metric tensor
    type(ICE_vector_3D_type) :: dlg(2)                 ! Ghost cell average cell length
    real(R8) :: volg(2)                                 ! Ghost cell volume
  end type bc_type

  !! ------------------------------------------------------
  !! ICE-SPECIFIC EXTENSIONS
  !! ------------------------------------------------------
  type :: ICE_gas_phase_type
    real(R8), dimension(:,:,:),   allocatable :: dt
    real(R8), dimension(:,:,:),   allocatable :: R, gam
    real(R8), dimension(:,:,:),   allocatable :: k, mu
    real(R8), dimension(:,:,:,:), allocatable :: prim
    ! x(m,i,j,k): what material m finds in the gas of the cell (set_gas_fraction): the vapour mass fraction of an
    ! evaporating material (0, a dry gas, unless a coupler sets it), the effective oxidiser mole fraction of a Beckstead
    ! one (1 unless a coupler sets it)
    real(R8), dimension(:,:,:,:), allocatable :: x
  end type ICE_gas_phase_type

  type :: ICE_cond_phase_type
    real(R8), dimension(:,:,:),     allocatable :: dt, tau, beta
    real(R8), dimension(:,:,:,:),   allocatable :: prim, prim_old
    ! source: the rates at which the drops gain mass, momentum, energy (and the other slots), per unit volume and
    ! time, in the stage being integrated. After a step of a two-way coupled run it holds the step's rates instead:
    ! the stages weighted as the update weighs them, which is what the family exchanged with the gas.
    real(R8), dimension(:,:,:,:),   allocatable :: source, residual
    ! What the family exchanges beyond its own cells. A coupler reads and writes these through ICE_Mod_Exchange only.
    ! heat: the heat of reaction of the mass that burns, per unit volume and time [W/m^3]; 0 where nothing burns
    real(R8), dimension(:,:,:),     allocatable :: heat
    ! removed: what the burn-out removed from the cell and the coupler has not taken yet, per unit volume: the gas's
    ! mass, momentum (3) and energy, then the generated mass (as exchange_t)
    real(R8), dimension(:,:,:,:),   allocatable :: removed
    ! burn: the mass the drops burn, per unit volume and time, in the stage being integrated
    real(R8), dimension(:,:,:),     allocatable :: burn
    ! gen_rate: the mass the family's burning generated over its last step, per unit volume and time, weighted over
    ! the stages as source is: mass, momentum (3), energy. It left the drops but does not reach the gas.
    ! gen_due: the same as a birth packet, with the number of drops, still to be born in the generation family
    ! at the end of the step (and the generated mass of the step's burn-out)
    real(R8), dimension(:,:,:,:),   allocatable :: gen_rate, gen_due
    ! What is added to the residual of every stage over the family's own step, per unit volume and time.
    ! imports: what a coupler set (births, absorptions, removals; ICE_Mod_Exchange), in the family's conservative
    ! slots, allocated by the first clear_import_rates. births_gen: a steady run, what ICE's own burning families
    ! generated in their last step, as birth packets.
    real(R8), dimension(:,:,:,:),   allocatable :: imports, births_gen
    ! The running weighted sums of source and heat over the stages of a two-way coupled multi-stage step
    real(R8), dimension(:,:,:,:),   allocatable :: source_step
    real(R8), dimension(:,:,:),     allocatable :: heat_step
    real(R8), dimension(:,:,:,:),   allocatable :: gen_step     ! gen_rate's sum over the stages (add_stage_source)
    ! First ghost cells that hold an injected state (ghost_record, codes 401-403), which the
    ! reconstructions place at the boundary face; over prim's cells, never set on an interior one
    logical,  dimension(:,:,:),     allocatable :: inj
  end type ICE_cond_phase_type

  !> The band of a block of a mesh with cut-overlap boundaries solved at second order (ICE_Mod_CutBand): its cut cells,
  !> the members of its groups and every other cell that is not retired with one of those or a retired cell among its
  !> neighbours. A band cell's state at a face is its unit's state (its group's, or its own) plus the unit's gradient,
  !> weighted least squares over the units around it, limited at its open faces and pieces.
  type :: ICE_band_type
    integer :: ncell = 0, nunit = 0
    ! band cell s: its unit, and where the states of its faces are evaluated: faces 1 to 6 (-i, +i, -j, +j, -k, +k),
    ! the centroid of the open part of a listed face, the mean of the four nodes of any other
    integer,  dimension(:),     allocatable :: unit_of
    real(R8), dimension(:,:,:), allocatable :: xf           ! (3, 6, ncell)
    ! unit u: the cell holding its state (i j k; a group's holder), its position, its least-squares points (the cells
    ! i j k whose states it reads, ghost cells across one face of the block among them, pt_first(u) to pt_first(u+1)-1)
    ! with their weights (the gradient is sum_n pc(:, n) (U_n - U_c)), and the points where its gradient is limited
    ! (offsets from its position: the centroids of its open faces and pieces, tg_first(u) to tg_first(u+1)-1).
    ! pt_img(n) > 0: point n stands across an edge or a corner of the block, the image of cell pt(:, n) through the
    ! faces of the family-1 records img_rec(:, pt_img(n)) in turn (0 past the last)
    integer,  dimension(:,:),   allocatable :: rep          ! (3, nunit)
    real(R8), dimension(:,:),   allocatable :: xc           ! (3, nunit)
    integer,  dimension(:),     allocatable :: pt_first, tg_first
    integer,  dimension(:,:),   allocatable :: pt           ! (3, npt)
    integer,  dimension(:),     allocatable :: pt_img       ! (npt)
    integer,  dimension(:,:),   allocatable :: img_rec      ! (3, nimg)
    real(R8), dimension(:,:),   allocatable :: pc, tg       ! (3, npt), (3, ntg)
    ! the limited gradient of each unit's state in the stage of one family, (ncond_max, 3, nunit); zero for a unit at
    ! first order
    real(R8), dimension(:,:,:), allocatable :: grad
  end type ICE_band_type

  type, extends(block_type) :: ICE_block_type
    type(ICE_gas_phase_type),                 allocatable :: gas_phase
    type(ICE_cond_phase_type), dimension(:),  allocatable :: cond_phase
    integer :: ib = 0                                   ! The block's number in the mesh (Allocate_Block)
    ! On a mesh with cut-overlap boundaries (105, 106) only, on every block (Setup_Cut):
    ! cut_cls: 0 an active cell, 1 a cut cell (its vol is that of its open part), 2 a retired cell (inside the owner
    ! block: filled from it, never updated)
    integer,  dimension(:,:,:),   allocatable :: cut_cls
    ! cut_hold: the i j k of the cell that holds its group, for both members; the cell itself outside a group; 0 when
    ! retired. cut_mate: the i j k of the other member of its group; 0 outside one
    integer,  dimension(:,:,:,:), allocatable :: cut_hold, cut_mate
    ! cut_vgrp: the volume of its group, for both members; vol elsewhere
    real(R8), dimension(:,:,:),   allocatable :: cut_vgrp
    ! cut_x: the position a cell stands for, (3, 0:ni+1, 0:nj+1, 0:nk+1): the open centroid of a cut cell, the
    ! centroid of a group for both members, the position the cut file gives a retired cell; NaN where none is set
    real(R8), dimension(:,:,:,:), allocatable :: cut_x
    ! At second order only (setup_cut_band), on every block: cut_bidx the number of a band cell (0 elsewhere), cut_band
    ! the band; cut_x then holds the position of every interior cell and of the ghost cells across one face
    integer,  dimension(:,:,:),   allocatable :: cut_bidx
    type(ICE_band_type),          allocatable :: cut_band
  end type ICE_block_type

  !> The boundary cells of one family that this rank owns, each with its records
  !> in face order: cell c holds rec(first(c):first(c+1)-1).
  !> Built by build_local_bc_index; read by compute_bound.
  type :: ICE_bc_cells_type
    integer                            :: n = 0
    integer, dimension(:), allocatable :: first, rec
    ! With thread groups: the cells by owning group, tg_cell(tg_first(g):tg_first(g+1)-1) for group g
    integer, dimension(:), allocatable :: tg_cell, tg_first
  end type ICE_bc_cells_type

  !> The connection faces (101/201) of one family on one grid level. The flux of face cf is computed
  !> once, by its owner record, into F(:,cf): what enters the owner's cell through the face; the
  !> partner's cell takes its negative. Every rank numbers the faces alike (Pair_Connections), so a
  !> face's flux crosses ranks by its number.
  type :: ICE_conn_faces_type
    integer                               :: n = 0      ! faces of the family
    real(R8), dimension(:,:), allocatable :: F          ! (ncond, n)
    integer,  dimension(:),   allocatable :: prt        ! (n): the partner record of face cf
    real(R8), dimension(:),   allocatable :: bp         ! (n): the partner cell's detector weight, where that
                                                        !  cell lies on another rank (exchange_conn_beta)
    integer                               :: nown = 0   ! owner records in this rank's blocks
    integer,  dimension(:),   allocatable :: own        ! those records, in table order
    ! With thread groups: own by the group owning the record's block, own(tg_first(g):tg_first(g+1)-1) for group g
    integer,  dimension(:),   allocatable :: tg_first
  end type ICE_conn_faces_type

  !> What the cut file of a mesh with cut-overlap boundaries (105, 106) holds beyond the blocks' arrays (Setup_Cut,
  !> from INPUT/<prefix>cut.txt). grid%cut is allocated on such a mesh only: the test of every branch of the cut.
  type :: ICE_cut_type
    ! The pairs: (owner block H, cut block G), and the mean ratio h_H / h_G at the cut
    integer                               :: npair = 0
    integer,  dimension(:,:), allocatable :: pair        ! (2, npair)
    real(R8), dimension(:),   allocatable :: ratio       ! (npair)
    ! The listed faces: (block, direction d, i, j, k), the face between index i and i+1 along d, and the centroid of
    ! its open part (of the whole face when closed); their area and normal are those of the blocks' face arrays
    integer                               :: nface = 0
    integer,  dimension(:,:), allocatable :: face        ! (5, nface)
    real(R8), dimension(:,:), allocatable :: face_x      ! (3, nface)
    ! The pieces: the owner's cell and its 105 face (b, i, j, k, f), the cut cell (b, i, j, k), the area vector,
    ! pointing out of the owner, and the centroid
    integer                               :: npiece = 0
    integer,  dimension(:,:), allocatable :: pc_h        ! (5, npiece)
    integer,  dimension(:,:), allocatable :: pc_g        ! (4, npiece)
    real(R8), dimension(:,:), allocatable :: pc_S, pc_x  ! (3, npiece)
    ! The pieces of the 105 record of boundary cell n of grid%bc (entries (n-1)*ngroups+1 to n*ngroups):
    ! rec_pc(rec_first(n):rec_first(n+1)-1), in the order of the file
    integer,  dimension(:),   allocatable :: rec_first, rec_pc
    ! The cut cells (b, i, j, k) in the order of the file, and the pieces of cut cell c:
    ! cell_pc(cell_first(c):cell_first(c+1)-1), in the order of the file
    integer                               :: ncut = 0
    integer,  dimension(:,:), allocatable :: cut         ! (4, ncut)
    integer,  dimension(:),   allocatable :: cell_first, cell_pc
    ! The retired cells (b, i, j, k) and their donors in the owner block: donor q of retired cell r is
    ! ret_d(:, q), q = ret_first(r) to ret_first(r+1)-1, (b, i, j, k), of weight ret_w(q)
    integer                               :: nret = 0
    integer,  dimension(:,:), allocatable :: ret         ! (4, nret)
    integer,  dimension(:),   allocatable :: ret_first
    integer,  dimension(:,:), allocatable :: ret_d
    real(R8), dimension(:),   allocatable :: ret_w
    ! The groups: the member that holds the group and the other one (b, i, j, k), and the group's volume (the sum of
    ! its members' vol)
    integer                               :: ngroup = 0
    integer,  dimension(:,:), allocatable :: grp_hold, grp_mate   ! (4, ngroup)
    real(R8), dimension(:),   allocatable :: grp_vol
    ! The cells that step as one (the time step on their open geometry): every group, then every cut cell in no
    ! group. Unit u: its members (b, i, j, k) unit_c(:, 1:unit_n(u), u), the number of each member among the cut
    ! cells (0 for an active member), unit_q(:, u), and its volume unit_v(u)
    integer                                 :: nunit = 0
    integer,  dimension(:),     allocatable :: unit_n
    integer,  dimension(:,:,:), allocatable :: unit_c     ! (4, 2, nunit)
    integer,  dimension(:,:),   allocatable :: unit_q     ! (2, nunit)
    real(R8), dimension(:),     allocatable :: unit_v
    ! The entries of grid%bc filled after the record loop of the ghost fill: the 106 records, whose donors may lie in
    ! the owner's first ghost layer; then, once the retired cells are filled, the records whose own cell is a retired
    ! cell (a connection on one is refused at set-up, a chimera record never stands beside a cut)
    integer,  dimension(:),     allocatable :: post106, refill
    ! The flux of each piece in the stage of one family, out of the owner's cell (ncond_max, npiece)
    real(R8), dimension(:,:),   allocatable :: pc_F
    ! At second order only (setup_cut_band): the owner's cells that hold pieces (b, i, j, k), the one of each piece,
    ! and the gradient of each one's state in the stage of one family (ncond_max, 3, nhc)
    integer                                 :: nhc = 0
    integer,  dimension(:,:),   allocatable :: hc
    integer,  dimension(:),     allocatable :: pc_hc
    real(R8), dimension(:,:,:), allocatable :: hc_g
  end type ICE_cut_type

  type, extends(bc_type) :: ICE_bc_type
    integer  :: nrec = 0                                ! The number of its record in the BC file
    integer  :: p                                       ! Particle group index
    real(R8) :: massflux, velocity, temperature
    real(R8) :: alpha, beta, radius
    logical  :: normal_dir = .false.                    ! Inlet direction `normal`: the inward face normal
    real(R8) :: gfixed = 0._R8                          ! 401: G, the fixed mass flux of the cell over every dispersed phase
    real(R8) :: delta = 0._R8                           ! Acceleration length [m] of a 411 / 413 record (stored as
                                                        !  401 / 403), > 0: the speed ratio of the drag law over it
                                                        !  replaces kV (Lib_Ghost, Lib_Injection); 0 otherwise
    ! The last speed ratio over delta (speed_ratio): the bits of its inputs (U, rho_g, mu_g, T_g, gamma, R, T_p, rho_p,
    ! radius, delta, drag selector) and the ratio, reused while every input keeps its bits
    logical      :: memo_set = .false.
    integer(I8)  :: memo_key(11) = 0_I8
    real(R8)     :: memo_ratio = 0._R8
    type(time_series_type) :: BCtime
  end type ICE_bc_type

  !! ------------------------------------------------------
  !! COMPOUND TYPES
  !! ------------------------------------------------------
  type :: ICE_domain_type
    real(R8) :: time     = 0._R8
    real(R8) :: dtglobal = 0._R8
    real(R8) :: dt_given = 0._R8   ! the next step of a time-accurate run, given by a coupler (ICE_Mod_Step); 0: none
    real(R8) :: dt_limit = 0._R8   ! the step next_step returned last, the most give_step accepts; 0: none since a step
    integer  :: iter     = 0
    integer  :: itermax  = 0
    integer  :: nb       = 0
    integer  :: nbound   = 0
    ! Grid arrays
    integer, dimension(:,:), allocatable             :: n_bf
    type(ICE_block_type), dimension(:), allocatable  :: blk
    type(ICE_bc_type),    dimension(:), allocatable  :: bc
    ! MPI local BC indices (built by build_local_bc_index)
    integer                              :: n_local_bc = 0
    integer, dimension(:), allocatable  :: local_bc_idx
    integer                              :: n_local_bs = 0
    integer, dimension(:), allocatable  :: local_bs_idx
    type(ICE_bc_cells_type), dimension(:), allocatable :: bcells   ! one per family
    ! The same records grouped by family: family p is local_bc_grp(grp_first(p):grp_first(p+1)-1)
    integer, dimension(:), allocatable  :: local_bc_grp, grp_first
    ! With thread groups: positions in local_bc_grp by family and owning group -- family p, group g is
    ! local_bc_grp(tg_bc(tg_bc_first(g,p):tg_bc_first(g+1,p)-1))
    integer, dimension(:),   allocatable :: tg_bc
    integer, dimension(:,:), allocatable :: tg_bc_first
    type(ICE_conn_faces_type), dimension(:), allocatable :: conn   ! one per family: the connection faces' fluxes
    type(ICE_cut_type), allocatable :: cut   ! a mesh with cut-overlap boundaries (105, 106) only (Setup_Cut)
  end type ICE_domain_type

  type :: ICE_simulation_type
    type(ICE_domain_type), allocatable :: domain(:)
    type(ORION_data)                   :: OCP
    type(ORION_data),      allocatable :: ODP(:)
  end type ICE_simulation_type

end module ICE_Advanced_Types_m

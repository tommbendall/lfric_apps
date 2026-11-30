!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> @brief Performs the fountain buster
module fountain_buster_kernel_mod

  use argument_mod,          only: arg_type, GH_READ, GH_WRITE,                &
                                   GH_FIELD, GH_SCALAR, GH_REAL, CELL_COLUMN,  &
                                    STENCIL, CROSS2D
  use constants_mod,         only: r_tran, i_def, EPS_R_TRAN
  use fs_continuity_mod,     only: W2H, W3
  use kernel_mod,            only: kernel_type
  use reference_element_mod, only: W, E, N, S

  implicit none

  private

  !-----------------------------------------------------------------------------
  ! Public types
  !-----------------------------------------------------------------------------
  !> The type declaration for the kernel. Contains the metadata needed by the
  !> Psy layer.
  !>
  type, public, extends(kernel_type) :: fountain_buster_kernel_type
    private
    type(arg_type) :: meta_args(6) = (/                                        &
        arg_type(GH_FIELD,  GH_REAL, GH_WRITE, W3),                            &
        arg_type(GH_FIELD,  GH_REAL, GH_READ,  W3,  STENCIL(CROSS2D)),         &
        arg_type(GH_FIELD,  GH_REAL, GH_READ,  W2H),                           &
        arg_type(GH_FIELD,  GH_REAL, GH_READ,  W3),                            &
        arg_type(GH_SCALAR, GH_REAL, GH_READ),                                 &
        arg_type(GH_SCALAR, GH_REAL, GH_READ)                                  &
    /)
    integer :: operates_on = CELL_COLUMN
  contains
    procedure, nopass :: fountain_buster_code
  end type

  !-----------------------------------------------------------------------------
  ! Contained functions/subroutines
  !-----------------------------------------------------------------------------
  public :: fountain_buster_code

contains

!> @brief Performs the fountain buster
!> @param[in]     nlayers           Number of layers in the mesh
!> @param[in,out] increment         Increment field to calculate
!> @param[in]     field             Field being transported
!> @param[in]     stencil_sizes     Sizes of stencil in each direction
!> @param[in]     max_stencil_size  Maximum size of stencil in any direction
!> @param[in]     stencil_map       Map from stencil index to field DoF
!> @param[in]     wind              Transporting horizontal wind
!> @param[in]     drop_off_factor   Fountain buster drop off factor
!> @param[in]     ndf_w3            Num of DoFs per cell for W3
!> @param[in]     undf_w3           Num of DoFs per partition for W3
!> @param[in]     map_w3            DoFmap for W3
!> @param[in]     ndf_w2h           Num of DoFs per cell for W2H
!> @param[in]     undf_w2h          Num of DoFs per partition for W2H
!> @param[in]     map_w2h           DoFmap for W2H
subroutine fountain_buster_code(                                               &
    nlayers,                                                                   &
    increment, field, stencil_sizes, max_stencil_size, stencil_map,            &
    wind, volume, dt, drop_off_factor,                                         &
    ndf_w3, undf_w3, map_w3,                                                   &
    ndf_w2h, undf_w2h, map_w2h                                                 &
)

  implicit none

  ! Arguments
  integer(kind=i_def), intent(in)    :: nlayers
  integer(kind=i_def), intent(in)    :: ndf_w2h, undf_w2h
  integer(kind=i_def), intent(in)    :: ndf_w3, undf_w3
  integer(kind=i_def), intent(in)    :: map_w2h(ndf_w2h)
  integer(kind=i_def), intent(in)    :: map_w3(ndf_w3)
  integer(kind=i_def), intent(in)    :: max_stencil_size
  integer(kind=i_def), intent(in)    :: stencil_sizes(4)
  integer(kind=i_def), intent(in)    :: stencil_map(ndf_w3,max_stencil_size,4)
  real(kind=r_tran),   intent(in)    :: drop_off_factor
  real(kind=r_tran),   intent(in)    :: dt
  real(kind=r_tran),   intent(inout) :: increment(undf_w3)
  real(kind=r_tran),   intent(in)    :: volume(undf_w3)
  real(kind=r_tran),   intent(in)    :: field(undf_w3)
  real(kind=r_tran),   intent(in)    :: wind(undf_w2h)

  real(kind=r_tran), parameter :: face_sign(4) =                               &
    (/ 1.0_r_tran, -1.0_r_tran, -1.0_r_tran, 1.0_r_tran /)

  real(kind=r_tran)   :: upwind(nlayers)
  real(kind=r_tran)   :: safe_wind(nlayers)
  real(kind=r_tran)   :: wind_centered(nlayers, 2)
  real(kind=r_tran)   :: stagnation(nlayers, 4)
  real(kind=r_tran)   :: sum_stagnation(nlayers)
  integer(kind=i_def) :: df, k, b_idx, t_idx, xy_idx
  integer(kind=i_def) :: W_b_idx, W_t_idx, E_b_idx, E_t_idx
  integer(kind=i_def) :: S_b_idx, S_t_idx, N_b_idx, N_t_idx
  integer(kind=i_def) :: w3_b_idx, w3_t_idx, st_b_idx, st_t_idx

  ! Array indices
  W_b_idx = map_w2h(W)
  W_t_idx = map_w2h(W) + nlayers - 1
  E_b_idx = map_w2h(E)
  E_t_idx = map_w2h(E) + nlayers - 1
  S_b_idx = map_w2h(S)
  S_t_idx = map_w2h(S) + nlayers - 1
  N_b_idx = map_w2h(N)
  N_t_idx = map_w2h(N) + nlayers - 1

  ! Calculate wind at cell centres
  wind_centered(:,1) = 0.5_r_tran * (                                          &
      wind(E_b_idx:E_t_idx) + wind(W_b_idx:W_t_idx)                            &
  )
  wind_centered(:,2) = 0.5_r_tran * (                                          &
      wind(N_b_idx:N_t_idx) + wind(S_b_idx:S_t_idx)                            &
  )

  ! Calculate stagnation for each face of the cell
  do df = 1, ndf_w2h
    b_idx = map_w2h(df)
    t_idx = map_w2h(df) + nlayers - 1
    xy_idx = MOD(df-1, 2) + 1
    w3_b_idx = map_w3(1)
    w3_t_idx = map_w3(1) + nlayers - 1

    ! Is 1 when this is the upwind cell
    upwind(:) = 0.5_r_tran * (                                                 &
      1.0_r_tran + SIGN(1.0_r_tran, face_sign(df)*wind(b_idx:t_idx))           &
    )
    safe_wind(:) = MAX(ABS(wind(b_idx:t_idx)), EPS_R_TRAN)                     &
      * SIGN(1.0_r_tran, wind(b_idx:t_idx))

    stagnation(:, df) =                                                        &
      face_sign(df)*upwind(:)*wind(b_idx:t_idx)/volume(w3_b_idx:w3_t_idx)      &
      * MIN(                                                                   &
          MAX(                                                                 &
            1.0 - drop_off_factor*wind_centered(:,xy_idx) / safe_wind(:),      &
            0.0_r_tran),                                                       &
          1.0_r_tran                                                           &
      )
  end do

  ! Cap stagnation based on Courant number
  sum_stagnation(:) = dt * (                                                   &
    stagnation(:, W) + stagnation(:, E) + stagnation(:, S) + stagnation(:, N)  &
  )
  do k = 1, nlayers
    if (sum_stagnation(k) > 1.0_r_tran) then
      stagnation(k, :) = stagnation(k, :) / sum_stagnation(k)
    end if
  end do

  ! Calculate the increment
  increment(w3_b_idx:w3_t_idx) = 0.0_r_tran
  do df = 1, ndf_w2h
    b_idx = map_w2h(df)
    t_idx = b_idx + nlayers - 1
    w3_b_idx = map_w3(1)
    w3_t_idx = w3_b_idx + nlayers - 1
    st_b_idx = stencil_map(1, stencil_sizes(df), df)
    st_t_idx = st_b_idx + nlayers - 1

    increment(w3_b_idx:w3_t_idx) = increment(w3_b_idx:w3_t_idx)                &
       + dt * stagnation(:, df)                                                &
       * (field(st_b_idx:st_t_idx) - field(w3_b_idx:w3_t_idx))
  end do

end subroutine fountain_buster_code

end module fountain_buster_kernel_mod

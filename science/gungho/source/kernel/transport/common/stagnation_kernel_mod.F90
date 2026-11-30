!-----------------------------------------------------------------------------
! (c) Crown copyright 2026 Met Office. All rights reserved.
! The file LICENCE, distributed with this code, contains details of the terms
! under which the code may be used.
!-----------------------------------------------------------------------------
!> @brief Computes the stagnation field for the fountain buster.
module stagnation_kernel_mod

  use argument_mod,          only: arg_type, GH_READ, GH_INC,                  &
                                   GH_FIELD, GH_SCALAR, GH_REAL, CELL_COLUMN
  use constants_mod,         only: r_tran, i_def, EPS_R_TRAN
  use fs_continuity_mod,     only: W2H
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
  type, public, extends(kernel_type) :: stagnation_kernel_type
    private
    type(arg_type) :: meta_args(3) = (/                                        &
        arg_type(GH_FIELD,  GH_REAL, GH_INC,  W2H),                            &
        arg_type(GH_FIELD,  GH_REAL, GH_READ, W2H),                            &
        arg_type(GH_SCALAR, GH_REAL, GH_READ)                                  &
    /)
    integer :: operates_on = CELL_COLUMN
  contains
    procedure, nopass :: stagnation_code
  end type

  !-----------------------------------------------------------------------------
  ! Contained functions/subroutines
  !-----------------------------------------------------------------------------
  public :: stagnation_code

contains

!> @brief Computes the stagnation factor for the fountain buster
!> @param[in]     nlayers           Number of layers in the mesh
!> @param[in,out] stagnation        Stagnation field at W2H points
!> @param[in]     flux              Transporting horizontal flux
!> @param[in]     drop_off_factor   Fountain buster drop off factor
!> @param[in]     ndf_w2h           Num of DoFs per cell for W2H
!> @param[in]     undf_w2h          Num of DoFs per partition for W2H
!> @param[in]     map_w2h           DoFmap for W2H
subroutine stagnation_code(                                                    &
    nlayers,                                                                   &
    stagnation, flux, drop_off_factor,                                         &
    ndf_w2h, undf_w2h, map_w2h                                                 &
)

  implicit none

  ! Arguments
  integer(kind=i_def), intent(in)    :: nlayers
  integer(kind=i_def), intent(in)    :: ndf_w2h, undf_w2h
  integer(kind=i_def), intent(in)    :: map_w2h(ndf_w2h)
  real(kind=r_tran),   intent(in)    :: drop_off_factor
  real(kind=r_tran),   intent(inout) :: stagnation(undf_w2h)
  real(kind=r_tran),   intent(in)    :: flux(undf_w2h)

  real(kind=r_tran), parameter :: face_sign(4) =                               &
    (/ 1.0_r_tran, -1.0_r_tran, -1.0_r_tran, 1.0_r_tran /)

  real(kind=r_tran)   :: upwind(nlayers)
  real(kind=r_tran)   :: safe_flux(nlayers)
  real(kind=r_tran)   :: flux_centered(nlayers, 2)
  integer(kind=i_def) :: df, b_idx, t_idx, xy_idx
  integer(kind=i_def) :: W_b_idx, W_t_idx, E_b_idx, E_t_idx
  integer(kind=i_def) :: S_b_idx, S_t_idx, N_b_idx, N_t_idx

  ! Array indices
  W_b_idx = map_w2h(W)
  W_t_idx = map_w2h(W) + nlayers - 1
  E_b_idx = map_w2h(E)
  E_t_idx = map_w2h(E) + nlayers - 1
  S_b_idx = map_w2h(S)
  S_t_idx = map_w2h(S) + nlayers - 1
  N_b_idx = map_w2h(N)
  N_t_idx = map_w2h(N) + nlayers - 1

  ! Calculate flux at cell centres
  flux_centered(:,1) = 0.5_r_tran * (                                          &
      flux(E_b_idx:E_t_idx) + flux(W_b_idx:W_t_idx)                            &
  )
  flux_centered(:,2) = 0.5_r_tran * (                                          &
      flux(N_b_idx:N_t_idx) + flux(S_b_idx:S_t_idx)                            &
  )

  do df = 1, ndf_w2h
    b_idx = map_w2h(df)
    t_idx = map_w2h(df) + nlayers - 1
    xy_idx = MOD(df-1, 2) + 1

    ! Is 1 when this is the upwind cell of the flux
    upwind(:) = 0.5_r_tran * (                                                 &
      1.0_r_tran + SIGN(1.0_r_tran, face_sign(df)*flux(b_idx:t_idx))           &
    )
    safe_flux(:) = MAX(ABS(flux(b_idx:t_idx)), EPS_R_TRAN)                     &
      * SIGN(1.0_r_tran, flux(b_idx:t_idx))

    stagnation(b_idx:t_idx) = stagnation(b_idx:t_idx) + upwind(:)              &
      * MIN(                                                                   &
          MAX(                                                                 &
            (flux(b_idx:t_idx) - drop_off_factor*flux_centered(:,xy_idx))      &
            / safe_flux(:),                                                    &
            0.0_r_tran),                                                       &
          1.0_r_tran                                                           &
      )
  end do

end subroutine stagnation_code

end module stagnation_kernel_mod

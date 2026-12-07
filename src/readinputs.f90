SUBROUTINE readinputs
  USE basic,            ONLY: basic_readinputs
  ! Additional data specific for a new run
  USE closure,          ONLY: closure_readinputs
  USE collision,        ONLY: collision_readinputs
  USE diagnostics,      ONLY: diag_readinputs
  USE geometry,         ONLY: geometry_readinputs
  USE grid,             ONLY: grid_readinputs
  USE initial,          ONLY: initial_readinputs
  USE linear_growth,    ONLY: lin_readinputs
  USE adaptive_dt,      ONLY: adaptive_dt_readinputs
  USE model,            ONLY: model_readinputs
  USE species,          ONLY: species_readinputs
  USE time_integration, ONLY: time_integration_readinputs
  USE units,            ONLY: units_readinputs

  USE prec_const
  IMPLICIT NONE

  !WRITE(*,'(a/)') '=== Define additional data for a new run ==='

  ! The input file must be in the same order as the following read routines commands (eg spacegrid then output then model)

  ! Load grid data from input file
  ! TIME_STEPPING first (it is read with a rewind, so its place in the file
  ! does not matter; the convention is at the top)
  CALL basic_readinputs

  CALL grid_readinputs

  ! Load geometry parameters
  CALL geometry_readinputs

  ! Load diagnostic options from input file
  CALL diag_readinputs

  ! Load model parameters from input file
  CALL model_readinputs

  ! Load parameters for moment closure scheme
  CALL closure_readinputs
  
  ! Load model parameters from input file
  CALL species_readinputs

  ! Load collision parameters from input file
  CALL collision_readinputs

  ! Load initial condition parameters from input file
  CALL initial_readinputs

  ! Load parameters for time integration from input file
  CALL time_integration_readinputs

  ! Load reference profile data in phys. units
  CALL units_readinputs

  ! Load the linear growth rate measurement options. This one rewinds the input
  ! file and tolerates a missing namelist, so it does not have to be positional.
  CALL lin_readinputs

  ! Load the adaptive time step options. Same optional, rewinding read.
  CALL adaptive_dt_readinputs

END SUBROUTINE readinputs

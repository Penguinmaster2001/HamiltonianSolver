use crate::equation::Equation;
use crate::integrator::Integrator;
use crate::solver::{
    BodyState,
    SimParameters,
};
use nalgebra::RealField;



pub struct VelocityVerletIntegrator;



impl VelocityVerletIntegrator
{
    pub fn new() -> Self
    {
        Self {}
    }
}



impl Default for VelocityVerletIntegrator
{
    fn default() -> Self
    {
        Self::new()
    }
}



impl<T: RealField + Copy> Integrator<T> for VelocityVerletIntegrator
{
    fn integrate<E: Equation<T>>(
        &self,
        previous_states: &[BodyState<T>],
        equation: &E,
        sim_params: &SimParameters<T>,
    ) -> BodyState<T>
    {
        let prev_state = previous_states.last().expect("Should have initial state.");
        let h = sim_params.time_step;
        let half = T::one() / (T::one() + T::one());

        let d0 = equation.derivatives(prev_state);

        let mut next_state = BodyState {
            position: prev_state.position + d0.velocity * h + d0.acceleration * (h * h * half),
            velocity: prev_state.velocity,
            time: prev_state.time + h,
        };

        let d1 = equation.derivatives(&next_state);

        next_state.velocity =
            prev_state.velocity + (d0.acceleration + d1.acceleration) * (h * half);

        next_state
    }
}



pub struct HamiltonianVelocityVerletIntegrator;



impl HamiltonianVelocityVerletIntegrator
{
    pub fn new() -> Self
    {
        Self {}
    }
}



impl Default for HamiltonianVelocityVerletIntegrator
{
    fn default() -> Self
    {
        Self::new()
    }
}

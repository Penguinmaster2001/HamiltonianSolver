use crate::{
    equation::Equation,
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::{
        HamiltonianIntegrator,
        Integrator,
    },
    solver::{
        BodyState,
        SimParameters,
    },
};
use nalgebra::RealField;



pub struct EulerIntegrator;



impl EulerIntegrator
{
    pub fn new() -> Self
    {
        EulerIntegrator {}
    }
}



impl Default for EulerIntegrator
{
    fn default() -> Self
    {
        Self::new()
    }
}



impl<T: RealField + Copy> Integrator<T> for EulerIntegrator
{
    fn integrate<E: Equation<T>>(
        &self,
        previous_states: &[crate::solver::BodyState<T>],
        equation: &E,
        sim_params: &SimParameters<T>,
    ) -> BodyState<T>
    {
        let prev_state = previous_states.last().expect("Should have initial state.");
        let derivatives = equation.derivatives(prev_state);
        let mut next_state = *prev_state;

        // next_state.velocity += derivatives.acceleration * sim_params.time_step;
        // next_state.position += (derivatives.velocity
        //     + (derivatives.acceleration * sim_params.time_step))
        //     * sim_params.time_step
        //     / (T::one() + T::one());

        next_state.position += derivatives.velocity * sim_params.time_step;
        next_state.velocity += derivatives.acceleration * sim_params.time_step;
        next_state.time += sim_params.time_step;

        next_state
    }
}



pub struct HamiltonianEulerIntegrator;



impl HamiltonianEulerIntegrator
{
    pub fn new() -> Self
    {
        Self {}
    }
}



impl Default for HamiltonianEulerIntegrator
{
    fn default() -> Self
    {
        Self::new()
    }
}



impl<T: RealField + Copy, const N: usize> HamiltonianIntegrator<T, N> for HamiltonianEulerIntegrator
{
    fn integrate<S: HamiltonianSystem<T, N>>(
        &self,
        previous_states: &[PhaseState<T, N>],
        system: &S,
        dt: T,
    ) -> PhaseState<T, N>
    {
        let prev = previous_states.last().expect("Should have initial state.");
        let deriv = system.rhs(prev);

        PhaseState {
            q: prev.q + deriv.dq * dt,
            p: prev.p + deriv.dp * dt,
            t: prev.t + dt,
        }
    }
}

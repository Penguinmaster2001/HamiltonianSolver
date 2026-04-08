use crate::{
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::HamiltonianIntegrator,
};
use nalgebra::{
    RealField,
    Vector3,
};



#[derive(Clone, Copy)]
pub struct SimParameters<T>
{
    pub time_step: T,
}



#[derive(Clone, Copy)]
pub struct BodyState<T>
{
    pub position: Vector3<T>,
    pub velocity: Vector3<T>,
    pub time: T,
}



pub struct BodyDerivatives<T>
{
    pub velocity: Vector3<T>,
    pub acceleration: Vector3<T>,
}



pub struct SimResult<T, const N: usize>
{
    pub state_history: Vec<PhaseState<T, N>>,
    pub sim_params: SimParameters<T>,
}



pub fn solve<T: RealField + Copy, E: HamiltonianSystem<T, 4>, I: HamiltonianIntegrator<T, 4>>(
    steps: usize,
    initial_value: &PhaseState<T, 4>,
    sim_params: &SimParameters<T>,
    integrator: &I,
    equation: &E,
) -> SimResult<T, 4>
{
    let mut states = Vec::with_capacity(steps);

    states.push(*initial_value);

    for _ in 0..steps
    {
        let state = integrator.integrate(&states, equation, sim_params.time_step);
        states.push(state);
        if state.q[1] < T::one() + T::one()
        {
            break;
        }
    }

    SimResult {
        state_history: states,
        sim_params: *sim_params,
    }
}

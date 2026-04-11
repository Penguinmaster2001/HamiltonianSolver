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



#[derive(Debug)]
pub struct SeriesParams<T, const N: usize, H: HamiltonianSystem<T, N>>
{
    pub initial_value: PhaseState<T, N>,
    pub end_time: T,
    pub system: H,
    pub num_points: Option<usize>,
}



pub fn solve<
    T: RealField + Copy,
    H: HamiltonianSystem<T, N>,
    I: HamiltonianIntegrator<T, N>,
    const N: usize,
>(
    steps: usize,
    params: &SeriesParams<T, N, H>,
    sim_params: &SimParameters<T>,
    integrator: &I,
) -> SimResult<T, N>
{
    let mut states = Vec::with_capacity(params.num_points.unwrap_or(2 * steps));
    let skip = match params.num_points
    {
        Some(num_points) => (steps / num_points).max(1),
        None => 1,
    };

    states.push(params.initial_value);
    let mut prev = params.initial_value;

    for step in 0..steps
    {
        let state = integrator.integrate(&[prev], &params.system, sim_params.time_step);
        prev = state;
        if step.is_multiple_of(skip)
        {
            // print!("{step} / {steps}: {}, ", state.t);
            states.push(state);
        }

        if state.q[1] < T::one() + T::one()
        {
            println!("Under EH at step {step}, time {}", state.t);
            break;
        }
    }

    // println!("Steps: {}", states.len());

    SimResult {
        state_history: states,
        sim_params: *sim_params,
    }
}

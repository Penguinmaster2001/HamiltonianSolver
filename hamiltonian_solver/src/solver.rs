use crate::equation::Equation;
use nalgebra::{
    RealField,
    Vector3,
};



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



pub fn solve<T: RealField + Copy, E: Equation<T>>(
    steps: usize,
    sim_params: &SimParameters<T>,
    equation: &E,
    initial_value: &BodyState<T>,
) -> Vec<BodyState<T>>
{
    let mut states = Vec::with_capacity(steps);

    states.push(*initial_value);

    for _ in 0..steps
    {
        let prev_state = states.last().expect("Should have initial state.");
        let derivatives = equation.test_point(prev_state);
        let mut next_state = *prev_state;

        next_state.velocity += derivatives.acceleration * sim_params.time_step;
        next_state.position += (derivatives.velocity
            + (derivatives.acceleration * sim_params.time_step))
            * sim_params.time_step
            / (T::one() + T::one());
        next_state.time += sim_params.time_step;

        states.push(next_state);
    }

    states
}

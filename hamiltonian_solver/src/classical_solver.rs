use crate::solver::{
    BodyState,
    Equation,
    SimParameters,
    Solver,
};
use nalgebra::RealField;
use std::marker::PhantomData;



pub struct ClassicalSolver<T>
{
    numerical_type: PhantomData<T>,
}



impl<T: RealField + Copy> Solver<T> for ClassicalSolver<T>
{
    fn solve<E: Equation<T>>(
        steps: usize,
        params: SimParameters<T>,
        equation: E,
        initial_value: BodyState<T>,
    ) -> Vec<BodyState<T>>
    {
        let mut states = Vec::with_capacity(steps);

        let mut t = T::zero();

        states.push(BodyState {
            position: initial_value.position,
            velocity: initial_value.velocity,
            time: t,
        });

        for _ in 0..steps
        {
            let prev_state = states.last().expect("Should have initial state.");
            let derivatives = equation.test_point(prev_state);
            t += params.time_step;
            let mut next_state = *prev_state;
            next_state.velocity += derivatives.acceleration * params.time_step;
            next_state.position += (derivatives.velocity
                + (derivatives.acceleration * params.time_step))
                * params.time_step;
            states.push(next_state);
        }

        states
    }
}

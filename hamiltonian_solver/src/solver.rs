use std::marker::PhantomData;

use crate::{
    equation::Equation,
    integrator::Integrator,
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



pub struct Solver<T, E: Equation<T>, I: Integrator<T>>
{
    pub equation: E,
    pub integrator: I,
    _numerical_type: std::marker::PhantomData<T>,
}



pub struct SimResult<T>
{
    pub state_history: Vec<BodyState<T>>,
    pub sim_params: SimParameters<T>,
}



impl<T: RealField + Copy, E: Equation<T>, I: Integrator<T>> Solver<T, E, I>
{
    pub fn new(equation: E, integrator: I) -> Self
    {
        Self {
            equation,
            integrator,
            _numerical_type: PhantomData,
        }
    }



    pub fn solve(
        &self,
        steps: usize,
        initial_value: &BodyState<T>,
        sim_params: &SimParameters<T>,
    ) -> SimResult<T>
    {
        let mut states = Vec::with_capacity(steps);

        states.push(*initial_value);

        for _ in 0..steps
        {
            states.push(
                self.integrator
                    .integrate(&states, &self.equation, sim_params),
            );
        }

        SimResult {
            state_history: states,
            sim_params: *sim_params,
        }
    }
}

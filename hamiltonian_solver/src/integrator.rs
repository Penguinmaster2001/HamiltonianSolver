use crate::{
    equation::Equation,
    solver::{
        BodyState,
        SimParameters,
    },
};



pub mod euler;
pub mod rk4;
pub mod velocity_verlet_integrator;



pub trait Integrator<T>
{
    fn integrate<E: Equation<T>>(
        &self,
        previous_states: &[crate::solver::BodyState<T>],
        equation: &E,
        sim_params: &SimParameters<T>,
    ) -> BodyState<T>;
}

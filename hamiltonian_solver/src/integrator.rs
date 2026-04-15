use crate::{
    equation::Equation,
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
        SeparableHamiltonianSystem,
    },
    solver::{
        BodyState,
        SimParameters,
    },
};



pub mod euler;
pub mod gauss_legendre;
pub mod implicit_midpoint_integrator;
pub mod rk2;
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



pub trait HamiltonianIntegrator<T, const N: usize>
{
    fn integrate<S: HamiltonianSystem<T, N>>(
        &self,
        previous_states: &[PhaseState<T, N>],
        system: &S,
        dt: T,
    ) -> PhaseState<T, N>;
}



pub trait SeparableHamiltonianIntegrator<T, const N: usize>
{
    fn integrate<S: SeparableHamiltonianSystem<T, N>>(
        &self,
        previous_states: &[PhaseState<T, N>],
        system: &S,
        dt: T,
    ) -> PhaseState<T, N>;
}

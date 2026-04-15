use crate::equation::Equation;
use crate::hamiltonian_system::{
    HamiltonianSystem,
    PhaseState,
};
use crate::integrator::{
    HamiltonianIntegrator,
    Integrator,
};
use crate::solver::{
    BodyState,
    SimParameters,
};
use nalgebra::RealField;



pub struct Rk2Integrator;



impl Rk2Integrator
{
    pub fn new() -> Self
    {
        Self {}
    }
}



impl Default for Rk2Integrator
{
    fn default() -> Self
    {
        Self::new()
    }
}



impl<T: RealField + Copy, const N: usize> HamiltonianIntegrator<T, N> for Rk2Integrator
{
    fn integrate<S: HamiltonianSystem<T, N>>(
        &self,
        previous_states: &[PhaseState<T, N>],
        system: &S,
        dt: T,
    ) -> PhaseState<T, N>
    {
        let y0 = previous_states.last().expect("Should have initial state.");
        let half_dt = dt / (T::one() + T::one());

        let k1 = system.rhs(y0);

        let y1 = PhaseState {
            q: y0.q + k1.dq * half_dt,
            p: y0.p + k1.dp * half_dt,
            t: y0.t + half_dt,
        };
        let k2 = system.rhs(&y1);

        PhaseState {
            q: y0.q + k2.dq * dt,
            p: y0.p + k2.dp * dt,
            t: y0.t + dt,
        }
    }
}

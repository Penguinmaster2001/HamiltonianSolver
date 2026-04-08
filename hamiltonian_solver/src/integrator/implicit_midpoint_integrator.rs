use crate::{
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::HamiltonianIntegrator,
};
use core::slice;
use nalgebra::RealField;



pub struct ImplicitMidpointIntegrator<T, const N: usize, I: HamiltonianIntegrator<T, N>>
{
    pub tolerance: T,
    pub max_iterations: usize,
    pub prediction_integrator: I,
}



impl<T: RealField + Copy, const N: usize, I: HamiltonianIntegrator<T, N>>
    ImplicitMidpointIntegrator<T, N, I>
{
    pub fn new(tolerance: T, max_iterations: usize, prediction_integrator: I) -> Self
    {
        Self {
            tolerance,
            max_iterations,
            prediction_integrator,
        }
    }


    fn predictor<S: HamiltonianSystem<T, N>>(
        &self,
        system: &S,
        y_n: &PhaseState<T, N>,
        dt: T,
    ) -> PhaseState<T, N>
    {
        self.prediction_integrator
            .integrate(slice::from_ref(y_n), system, dt)
    }
}



impl<T: RealField + Copy, const N: usize, I: HamiltonianIntegrator<T, N>>
    HamiltonianIntegrator<T, N> for ImplicitMidpointIntegrator<T, N, I>
{
    fn integrate<S: HamiltonianSystem<T, N>>(
        &self,
        previous_states: &[PhaseState<T, N>],
        system: &S,
        dt: T,
    ) -> PhaseState<T, N>
    {
        let y_n = previous_states.last().expect("Should have initial state.");
        let half = (T::one() + T::one()).recip();
        let half_step = half * dt;
        let mut y_next = self.predictor(system, y_n, dt);

        for _ in 0..self.max_iterations
        {
            let midpoint = PhaseState {
                q: (y_n.q + y_next.q) * half,
                p: (y_n.p + y_next.p) * half,
                t: y_n.t + half_step,
            };

            let f_mid = system.rhs(&midpoint);

            let updated = PhaseState {
                q: y_n.q + f_mid.dq * dt,
                p: y_n.p + f_mid.dp * dt,
                t: y_n.t + dt,
            };

            let res_q = updated.q - y_n.q - f_mid.dq * dt;
            let res_p = updated.p - y_n.p - f_mid.dp * dt;
            let res_norm = res_q.norm().max(res_p.norm());

            y_next = updated;
            if res_norm <= self.tolerance
            {
                break;
            }
        }

        y_next
    }
}

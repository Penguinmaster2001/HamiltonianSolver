use crate::{
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::HamiltonianIntegrator,
};
use nalgebra::RealField;



pub struct ImplicitMidpointIntegrator<T>
{
    pub tolerance: T,
    pub max_iterations: usize,
}



impl<T: RealField + Copy> ImplicitMidpointIntegrator<T>
{
    pub fn new(tolerance: T, max_iterations: usize) -> Self
    {
        Self {
            tolerance,
            max_iterations,
        }
    }
}



impl<T: RealField + Copy> Default for ImplicitMidpointIntegrator<T>
{
    fn default() -> Self
    {
        Self {
            tolerance: nalgebra::convert(1.0e-12f64),
            max_iterations: 32,
        }
    }
}



impl<T: RealField + Copy, const N: usize> HamiltonianIntegrator<T, N>
    for ImplicitMidpointIntegrator<T>
{
    fn integrate<S: HamiltonianSystem<T, N>>(
        &self,
        previous_states: &[PhaseState<T, N>],
        system: &S,
        dt: T,
    ) -> PhaseState<T, N>
    {
        let y_n = previous_states.last().expect("Should have initial state.");
        let half = dt / (T::one() + T::one());

        let f_n = system.rhs(y_n);

        let mut y_next = PhaseState {
            q: y_n.q + f_n.dq * dt,
            p: y_n.p + f_n.dp * dt,
            t: y_n.t + dt,
        };

        let mut converged = false;
        for i in 0..self.max_iterations
        {
            let midpoint = PhaseState {
                q: (y_n.q + y_next.q) * half,
                p: (y_n.p + y_next.p) * half,
                t: y_n.t + half,
            };

            let f_mid = system.rhs(&midpoint);

            let updated = PhaseState {
                q: y_n.q + f_mid.dq * dt,
                p: y_n.p + f_mid.dp * dt,
                t: y_n.t + dt,
            };

            let q_err = (updated.q - y_next.q).norm();
            let p_err = (updated.p - y_next.p).norm();

            y_next = updated;

            if q_err <= self.tolerance && p_err <= self.tolerance
            {
                println!("Converged: {i}");
                converged = true;
                break;
            }
        }

        if !converged
        {
            println!("No convergence");
        }

        y_next
    }
}

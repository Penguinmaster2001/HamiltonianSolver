use crate::{
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::HamiltonianIntegrator,
};
use nalgebra::RealField;



pub struct GaussLegendre4<T, const N: usize>
{
    pub tolerance: T,
    pub max_iterations: usize,
}



impl<T: RealField + Copy, const N: usize> GaussLegendre4<T, N>
{
    pub fn new(tolerance: T, max_iterations: usize) -> Self
    {
        Self {
            tolerance,
            max_iterations,
        }
    }
}



impl<T: RealField + Copy, const N: usize> HamiltonianIntegrator<T, N> for GaussLegendre4<T, N>
{
    fn integrate<S: HamiltonianSystem<T, N>>(
        &self,
        previous_states: &[PhaseState<T, N>],
        system: &S,
        dt: T,
    ) -> PhaseState<T, N>
    {
        let y_n = previous_states.last().expect("Should have initial state.");

        let one = T::one();
        let two = one + one;
        let four = two + two;
        let six = two + two + two;
        let half = one / two;
        let sq3 = (one + one + one).sqrt();

        // 2-stage Gauss-Legendre Butcher tableau (order 4)
        let a11 = one / four;
        let a12 = one / four - sq3 / six;
        let a21 = one / four + sq3 / six;
        let a22 = one / four;

        // Stage nodes c1, c2 (abscissae)
        let c1 = half - sq3 / six;
        let c2 = half + sq3 / six;

        // Initial guess: evaluate RHS at Euler-predicted stage points
        // This mirrors the MATLAB: x1_guess = x + c1*dt*f(x)
        let f0 = system.rhs(y_n);

        let mut k1 = system.rhs(&PhaseState {
            q: y_n.q + f0.dq * (dt * c1),
            p: y_n.p + f0.dp * (dt * c1),
            t: y_n.t + dt * c1,
        });
        let mut k2 = system.rhs(&PhaseState {
            q: y_n.q + f0.dq * (dt * c2),
            p: y_n.p + f0.dp * (dt * c2),
            t: y_n.t + dt * c2,
        });

        // Fixed-point iteration on coupled stage equations:
        //   k1 = f(y_n + dt*(a11*k1 + a12*k2))
        //   k2 = f(y_n + dt*(a21*k1 + a22*k2))
        for _ in 0..self.max_iterations
        {
            let k1_new = system.rhs(&PhaseState {
                q: y_n.q + (k1.dq * a11 + k2.dq * a12) * dt,
                p: y_n.p + (k1.dp * a11 + k2.dp * a12) * dt,
                t: y_n.t + dt * c1,
            });
            let k2_new = system.rhs(&PhaseState {
                q: y_n.q + (k1.dq * a21 + k2.dq * a22) * dt,
                p: y_n.p + (k1.dp * a21 + k2.dp * a22) * dt,
                t: y_n.t + dt * c2,
            });

            // Residual: change in stage derivatives between iterations
            let res = (k1_new.dq - k1.dq)
                .norm()
                .max((k1_new.dp - k1.dp).norm())
                .max((k2_new.dq - k2.dq).norm())
                .max((k2_new.dp - k2.dp).norm());

            k1 = k1_new;
            k2 = k2_new;

            if res <= self.tolerance
            {
                break;
            }
        }

        // Final update: y_{n+1} = y_n + dt/2 * (k1 + k2)
        PhaseState {
            q: y_n.q + (k1.dq + k2.dq) * (half * dt),
            p: y_n.p + (k1.dp + k2.dp) * (half * dt),
            t: y_n.t + dt,
        }
    }
}

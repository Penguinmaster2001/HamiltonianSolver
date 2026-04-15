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



pub struct Rk4Integrator;



impl Rk4Integrator
{
    pub fn new() -> Self
    {
        Self {}
    }
}



impl Default for Rk4Integrator
{
    fn default() -> Self
    {
        Self::new()
    }
}



impl<T: RealField + Copy> Integrator<T> for Rk4Integrator
{
    fn integrate<E: Equation<T>>(
        &self,
        previous_states: &[BodyState<T>],
        equation: &E,
        sim_params: &SimParameters<T>,
    ) -> BodyState<T>
    {
        let y0 = previous_states.last().expect("Should have initial state.");
        let h = sim_params.time_step;
        let half_dt = h / (T::one() + T::one());
        let two = T::one() + T::one();
        let six = two + two + two;

        let k1 = equation.derivatives(y0);

        let y1 = BodyState {
            position: y0.position + k1.velocity * half_dt,
            velocity: y0.velocity + k1.acceleration * half_dt,
            time: y0.time + half_dt,
        };
        let k2 = equation.derivatives(&y1);

        let y2 = BodyState {
            position: y0.position + k2.velocity * half_dt,
            velocity: y0.velocity + k2.acceleration * half_dt,
            time: y0.time + half_dt,
        };
        let k3 = equation.derivatives(&y2);

        let y3 = BodyState {
            position: y0.position + k3.velocity * h,
            velocity: y0.velocity + k3.acceleration * h,
            time: y0.time + h,
        };
        let k4 = equation.derivatives(&y3);

        BodyState {
            position: y0.position
                + (k1.velocity + k2.velocity * two + k3.velocity * two + k4.velocity) * (h / six),
            velocity: y0.velocity
                + (k1.acceleration
                    + k2.acceleration * two
                    + k3.acceleration * two
                    + k4.acceleration)
                    * (h / six),
            time: y0.time + h,
        }
    }
}



pub struct HamiltonianRk4Integrator;



impl HamiltonianRk4Integrator
{
    pub fn new() -> Self
    {
        Self {}
    }
}



impl Default for HamiltonianRk4Integrator
{
    fn default() -> Self
    {
        Self::new()
    }
}



impl<T: RealField + Copy, const N: usize> HamiltonianIntegrator<T, N> for HamiltonianRk4Integrator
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
        let two = T::one() + T::one();
        let six = two + two + two;

        let k1 = system.rhs(y0);

        let y1 = PhaseState {
            q: y0.q + k1.dq * half_dt,
            p: y0.p + k1.dp * half_dt,
            t: y0.t + half_dt,
        };
        let k2 = system.rhs(&y1);

        let y2 = PhaseState {
            q: y0.q + k2.dq * half_dt,
            p: y0.p + k2.dp * half_dt,
            t: y0.t + half_dt,
        };
        let k3 = system.rhs(&y2);

        let y3 = PhaseState {
            q: y0.q + k3.dq * dt,
            p: y0.p + k3.dp * dt,
            t: y0.t + dt,
        };
        let k4 = system.rhs(&y3);

        PhaseState {
            q: y0.q + (k1.dq + k2.dq * two + k3.dq * two + k4.dq) * (dt / six),
            p: y0.p + (k1.dp + k2.dp * two + k3.dp * two + k4.dp) * (dt / six),
            t: y0.t + dt,
        }
    }
}

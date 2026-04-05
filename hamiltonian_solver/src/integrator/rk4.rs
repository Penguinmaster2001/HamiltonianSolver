use crate::equation::Equation;
use crate::integrator::Integrator;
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
        let half = h / (T::one() + T::one());
        let two = T::one() + T::one();
        let six = two + two + two;

        let k1 = equation.derivatives(y0);

        let y1 = BodyState {
            position: y0.position + k1.velocity * half,
            velocity: y0.velocity + k1.acceleration * half,
            time: y0.time + half,
        };
        let k2 = equation.derivatives(&y1);

        let y2 = BodyState {
            position: y0.position + k2.velocity * half,
            velocity: y0.velocity + k2.acceleration * half,
            time: y0.time + half,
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

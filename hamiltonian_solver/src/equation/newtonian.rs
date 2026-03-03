use crate::{
    equation::Equation,
    solver::{
        BodyDerivatives,
        BodyState,
    },
};
use nalgebra::RealField;



pub struct NewtonianEquation<T>
{
    pub mass: T,
}



impl<T> NewtonianEquation<T>
{
    pub fn new(mass: T) -> Self
    {
        Self { mass }
    }
}



impl<T: RealField + Copy> Equation<T> for NewtonianEquation<T>
{
    fn test_point(&self, state: &BodyState<T>) -> BodyDerivatives<T>
    {
        let mag = state.position.norm();

        BodyDerivatives {
            velocity: state.velocity,
            acceleration: state.position.scale(-self.mass / (mag * mag * mag)),
        }
    }



    fn total_energy(&self, state: &BodyState<T>) -> T
    {
        let grav_potential = -self.mass / state.position.norm();

        let kinetic = state.velocity.norm_squared() / (T::one() + T::one());

        kinetic + grav_potential
    }
}

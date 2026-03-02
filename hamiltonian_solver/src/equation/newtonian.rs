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
        let mag = state.position.magnitude();

        BodyDerivatives {
            velocity: state.velocity,
            acceleration: state.position.scale(-self.mass / (mag * mag * mag)),
        }
    }
}

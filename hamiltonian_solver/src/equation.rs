use crate::solver::{
    BodyDerivatives,
    BodyState,
};



pub mod newtonian;



pub trait Equation<T>
{
    fn test_point(&self, state: &BodyState<T>) -> BodyDerivatives<T>;

    fn total_energy(&self, state: &BodyState<T>) -> T;
}

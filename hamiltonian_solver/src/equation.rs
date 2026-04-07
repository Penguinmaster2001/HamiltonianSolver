use crate::solver::{
    BodyDerivatives,
    BodyState,
};



pub mod general_relativity;
pub mod newtonian;
pub mod schwarzschild;



pub trait Equation<T>
{
    fn derivatives(&self, state: &BodyState<T>) -> BodyDerivatives<T>;

    fn invariant(&self, state: &BodyState<T>) -> T;
}

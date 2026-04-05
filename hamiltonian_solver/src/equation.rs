use crate::solver::{
    BodyDerivatives,
    BodyState,
};



pub mod newtonian;



pub trait Equation<T>
{
    fn derivatives(&self, state: &BodyState<T>) -> BodyDerivatives<T>;

    fn invariant(&self, state: &BodyState<T>) -> T;
}

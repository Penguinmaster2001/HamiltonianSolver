use crate::{
    equation::Equation,
    solver::{
        BodyDerivatives,
        BodyState,
    },
};
use nalgebra::{
    Matrix4,
    RealField,
    Vector4,
    vector,
};
use std::marker::PhantomData;



pub trait Metric<T>
{
    fn hamiltonian_gradient(&self, x: &Vector4<T>, p: &Vector4<T>) -> Vector4<T>;



    fn inverse_matrix(&self, x: &Vector4<T>) -> Matrix4<T>;
}



pub struct GrEquation<T, M: Metric<T>>
{
    metric: M,
    _numerical_type: PhantomData<T>,
}



impl<T: RealField + Copy, M: Metric<T>> GrEquation<T, M>
{
    pub fn new(metric: M) -> Self
    {
        Self {
            metric,
            _numerical_type: PhantomData,
        }
    }



    fn four_momentum(&self, state: &BodyState<T>) -> Vector4<T>
    {
        let lorentz_factor = (T::one() - state.velocity.norm_squared()).sqrt().recip();

        println!("{lorentz_factor}, {}", state.velocity.norm_squared());

        vector!(
            T::one(),
            state.velocity.x,
            state.velocity.y,
            state.velocity.z
        )
        .scale(lorentz_factor)
    }



    fn four_position(&self, state: &BodyState<T>) -> Vector4<T>
    {
        vector!(
            state.time,
            state.position.x,
            state.position.y,
            state.position.z
        )
    }
}



impl<T: RealField + Copy, M: Metric<T>> Equation<T> for GrEquation<T, M>
{
    fn derivatives(&self, state: &BodyState<T>) -> BodyDerivatives<T>
    {
        let four_position = self.four_position(state);
        let four_momentum = self.four_momentum(state);

        println!("{:?}", four_momentum);

        BodyDerivatives {
            velocity: (self.metric.inverse_matrix(&four_position) * four_momentum).xyz(),
            acceleration: -self
                .metric
                .hamiltonian_gradient(&four_position, &four_momentum)
                .xyz(),
        }
    }



    fn invariant(&self, state: &BodyState<T>) -> T
    {
        self.four_momentum(state).norm()
    }
}



trait Vector4SpaceTimePolarExtension<T>
{
    fn proper_time(&mut self) -> &mut T;
    fn radius(&mut self) -> &mut T;
    fn phi(&mut self) -> &mut T;
    fn theta(&mut self) -> &mut T;
}



impl<T> Vector4SpaceTimePolarExtension<T> for Vector4<T>
{
    fn proper_time(&mut self) -> &mut T
    {
        &mut self.data.0[0][0]
    }

    fn radius(&mut self) -> &mut T
    {
        &mut self.data.0[0][1]
    }

    fn phi(&mut self) -> &mut T
    {
        &mut self.data.0[0][2]
    }

    fn theta(&mut self) -> &mut T
    {
        &mut self.data.0[0][3]
    }
}

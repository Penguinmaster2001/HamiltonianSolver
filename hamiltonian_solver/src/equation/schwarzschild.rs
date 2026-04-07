use crate::equation::general_relativity::Metric;
use nalgebra::{
    Matrix4,
    RealField,
    Vector4,
    matrix,
    vector,
};



pub struct Schwarzschild<T>
{
    pub s_radius: T,
}



impl<T> Schwarzschild<T>
{
    pub fn new(s_radius: T) -> Self
    {
        Self { s_radius }
    }
}



impl<T: RealField + Copy> Metric<T> for Schwarzschild<T>
{
    // (t, r, phi, theta)
    fn hamiltonian_gradient(&self, x: &Vector4<T>, p: &Vector4<T>) -> Vector4<T>
    {
        vector!(
            p.x / (T::one() - (self.s_radius / x.y)),
            ((self.s_radius / x.y) - T::one()),
            -p.z / (x.y * x.y),
            T::zero()
        )
    }



    fn inverse_matrix(&self, x: &Vector4<T>) -> Matrix4<T>
    {
        matrix![
            (T::one() - (self.s_radius / x.y)).recip(), T::zero(), T::zero(), T::zero();
            T::zero(), (self.s_radius / x.y) - T::one(), T::zero(), T::zero();
            T::zero(), T::zero(), -(x.z.sin() * x.z.sin()), T::zero();
            T::zero(), T::zero(), T::zero(), T::one();
        ]
    }
}

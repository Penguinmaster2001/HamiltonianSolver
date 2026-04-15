use crate::{
    equation::general_relativity::Metric,
    hamiltonian_system::PhaseState,
};
use nalgebra::{
    Matrix4,
    RealField,
    Vector4,
    matrix,
    vector,
};



#[derive(Debug)]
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
    fn inverse_metric(&self, x: &Vector4<T>) -> Matrix4<T>
    {
        let r = x[1];
        let theta = x[2];

        let f = T::one() - self.s_radius / r;
        let r2 = r * r;
        let sin_theta = theta.sin();
        let sin2 = sin_theta * sin_theta;

        matrix![
            f.recip(),   T::zero(),   T::zero(),       T::zero();
            T::zero(),  -f,           T::zero(),       T::zero();
            T::zero(),   T::zero(),  -r2.recip(),      T::zero();
            T::zero(),   T::zero(),   T::zero(),      -(r2 * sin2).recip();
        ]
    }



    fn d_inverse_metric(&self, x: &Vector4<T>) -> [Matrix4<T>; 4]
    {
        let zero = Matrix4::<T>::zeros();

        let r = x[1];
        let theta = x[2];

        let rs = self.s_radius;
        let one = T::one();
        let f = one - rs / r;
        let r2 = r * r;
        let r3 = r2 * r;
        let sin_theta = theta.sin();
        let cos_theta = theta.cos();
        let sin2 = sin_theta * sin_theta;
        let sin3 = sin2 * sin_theta;

        let d_t = zero;
        let d_phi = zero;

        let d_r = matrix![
            -(rs / r2) / (f * f),  T::zero(),   T::zero(),       T::zero();
             T::zero(),            -(rs / r2),  T::zero(),       T::zero();
             T::zero(),             T::zero(), -two::<T>() / r3, T::zero();
             T::zero(),             T::zero(),  T::zero(),       two::<T>() / (r3 * sin2);
        ];

        let d_theta = matrix![
            T::zero(), T::zero(), T::zero(), T::zero();
            T::zero(), T::zero(), T::zero(), T::zero();
            T::zero(), T::zero(), T::zero(), T::zero();
            T::zero(), T::zero(), T::zero(), two::<T>() * cos_theta / (r2 * sin3);
        ];

        [d_t, d_r, d_theta, d_phi]
    }
}



fn two<T: RealField>() -> T
{
    T::one() + T::one()
}



fn half<T: RealField>() -> T
{
    (T::one() + T::one()).recip()
}



fn three<T: RealField>() -> T
{
    T::one() + T::one() + T::one()
}



fn schwarzschild_initial_conditions<T: RealField + Copy>(
    schwarzschild_radius: T,
    radius_initial: T,
    angular_momentum: T,
    radial_momentum: T,
) -> (Vector4<T>, Vector4<T>)
{
    let g_tt = T::one() - schwarzschild_radius / radius_initial;

    let kinetic_energy = g_tt * radial_momentum * radial_momentum / two::<T>()
        + angular_momentum * angular_momentum / (two::<T>() * radius_initial * radius_initial);
    let pt = (two::<T>() * (kinetic_energy + half::<T>()) * g_tt).sqrt();

    let q = vector![T::zero(), radius_initial, T::frac_pi_2(), T::zero()];
    let p = vector![pt, radial_momentum, T::zero(), angular_momentum];

    (q, p)
}



impl<T: RealField + Copy> PhaseState<T, 4>
{
    pub fn circular_orbit(orbital_radius: T, metric: &Schwarzschild<T>) -> Option<Self>
    {
        if orbital_radius < three::<T>() * metric.s_radius
        {
            None
        }
        else
        {
            let angular_momentum = (orbital_radius.powi(2) * metric.s_radius
                / ((two::<T>() * orbital_radius) - (three::<T>() * metric.s_radius)))
                .sqrt();

            let (q, p) = schwarzschild_initial_conditions(
                metric.s_radius,
                orbital_radius,
                angular_momentum,
                T::zero(),
            );

            Some(PhaseState { q, p, t: T::zero() })
        }
    }



    pub fn trajectory(
        start_radius: T,
        angular_momentum_scale: T,
        metric: &Schwarzschild<T>,
    ) -> Option<Self>
    {
        if start_radius < three::<T>() * metric.s_radius
        {
            None
        }
        else
        {
            let angular_momentum = angular_momentum_scale
                * start_radius
                * (metric.s_radius
                    / ((two::<T>() * start_radius) - (three::<T>() * metric.s_radius)))
                    .sqrt();

            let (q, p) = schwarzschild_initial_conditions(
                metric.s_radius,
                start_radius,
                angular_momentum,
                T::zero(),
            );

            Some(PhaseState { q, p, t: T::zero() })
        }
    }
}

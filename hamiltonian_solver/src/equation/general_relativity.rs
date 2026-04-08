use crate::hamiltonian_system::{
    HamiltonianSystem,
    PhaseDerivatives,
    PhaseState,
};
use nalgebra::{
    Matrix4,
    RealField,
    SVector,
    Vector4,
};
use std::marker::PhantomData;



pub trait Metric<T>
{
    fn inverse_metric(&self, x: &Vector4<T>) -> Matrix4<T>;

    fn d_inverse_metric(&self, x: &Vector4<T>) -> [Matrix4<T>; 4];
}



#[derive(Debug)]
pub struct GrHamiltonian<T, M: Metric<T>>
{
    metric: M,
    _phantom: PhantomData<T>,
}



impl<T: RealField + Copy, M: Metric<T>> GrHamiltonian<T, M>
{
    pub fn new(metric: M) -> Self
    {
        Self {
            metric,
            _phantom: PhantomData,
        }
    }
}



impl<T: RealField + Copy, M: Metric<T>> HamiltonianSystem<T, 4> for GrHamiltonian<T, M>
{
    fn rhs(&self, state: &PhaseState<T, 4>) -> PhaseDerivatives<T, 4>
    {
        let g_inv = self.metric.inverse_metric(&state.q);
        let dg_inv = self.metric.d_inverse_metric(&state.q);

        let dq = g_inv * state.p;

        let mut dp = SVector::<T, 4>::zeros();
        let half = T::one() / (T::one() + T::one());

        for mu in 0..4
        {
            let v = state.p.transpose() * dg_inv[mu] * state.p;
            dp[mu] = -half * v[(0, 0)];
        }

        PhaseDerivatives { dq, dp }
    }



    fn hamiltonian(&self, state: &PhaseState<T, 4>) -> T
    {
        let g_inv = self.metric.inverse_metric(&state.q);
        let half = T::one() / (T::one() + T::one());

        half * (state.p.transpose() * g_inv * state.p)[(0, 0)]
    }



    fn invariants(&self, state: &PhaseState<T, 4>) -> Vec<(&'static str, T)>
    {
        vec![
            ("H", self.hamiltonian(state)),
            ("p_t", state.p[0]),
            ("p_phi", state.p[3]),
        ]
    }
}

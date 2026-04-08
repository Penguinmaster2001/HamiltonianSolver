#[derive(Clone, Copy, Debug)]
pub struct PhaseState<T, const N: usize>
{
    pub q: nalgebra::SVector<T, N>,
    pub p: nalgebra::SVector<T, N>,
    pub t: T,
}



#[derive(Clone, Copy, Debug)]
pub struct PhaseDerivatives<T, const N: usize>
{
    pub dq: nalgebra::SVector<T, N>,
    pub dp: nalgebra::SVector<T, N>,
}



pub trait HamiltonianSystem<T, const N: usize>
{
    fn rhs(&self, state: &PhaseState<T, N>) -> PhaseDerivatives<T, N>;

    fn hamiltonian(&self, state: &PhaseState<T, N>) -> T;

    fn invariants(&self, _state: &PhaseState<T, N>) -> Vec<(&'static str, T)>;
}



pub trait SeparableHamiltonianSystem<T, const N: usize>: HamiltonianSystem<T, N>
{
    fn dtdp(&self, p: &nalgebra::SVector<T, N>) -> nalgebra::SVector<T, N>;

    fn dvdq(&self, q: &nalgebra::SVector<T, N>) -> nalgebra::SVector<T, N>;
}

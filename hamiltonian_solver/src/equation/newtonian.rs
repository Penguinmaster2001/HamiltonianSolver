use crate::{
    equation::Equation,
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseDerivatives,
        PhaseState,
    },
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
    fn derivatives(&self, state: &BodyState<T>) -> BodyDerivatives<T>
    {
        let mag = state.position.norm();

        BodyDerivatives {
            velocity: state.velocity,
            acceleration: state.position.scale(-self.mass / (mag * mag * mag)),
        }
    }



    fn invariant(&self, state: &BodyState<T>) -> T
    {
        let grav_potential = -self.mass / state.position.norm();

        let kinetic = state.velocity.norm_squared() / (T::one() + T::one());

        kinetic + grav_potential
    }
}



pub struct NewtonianHamiltonian<T>
{
    pub mass: T,
}



impl<T: RealField + Copy> HamiltonianSystem<T, 3> for NewtonianHamiltonian<T>
{
    fn rhs(&self, state: &PhaseState<T, 3>) -> PhaseDerivatives<T, 3>
    {
        let r = state.q.norm();
        let accel = state.q.scale(-self.mass / (r * r * r));

        PhaseDerivatives {
            dq: state.p,
            dp: accel,
        }
    }



    fn hamiltonian(&self, state: &PhaseState<T, 3>) -> T
    {
        state.p.norm_squared() / (T::one() + T::one()) - self.mass / state.q.norm()
    }



    fn invariants(&self, state: &PhaseState<T, 3>) -> Vec<(&'static str, T)>
    {
        let l = state.q.cross(&state.p).norm();
        vec![("H", self.hamiltonian(state)), ("L", l)]
    }
}

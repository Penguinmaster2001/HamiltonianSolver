use nalgebra::Vector3;



pub struct BodyParameters<T>
{
    pub mass: T,
}



pub struct SimParameters<T>
{
    pub time_step: T,
}



#[derive(Clone, Copy)]
pub struct BodyState<T>
{
    pub position: Vector3<T>,
    pub velocity: Vector3<T>,
    pub time: T,
}



pub struct BodyDerivatives<T>
{
    pub velocity: Vector3<T>,
    pub acceleration: Vector3<T>,
}



pub trait Equation<T>
{
    fn test_point(&self, state: &BodyState<T>) -> BodyDerivatives<T>;
}



pub trait Solver<T>
{
    fn solve<E: Equation<T>>(
        steps: usize,
        params: SimParameters<T>,
        equation: E,
        initial_value: BodyState<T>,
    ) -> Vec<BodyState<T>>;
}

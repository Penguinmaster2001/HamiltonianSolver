use nalgebra::Vector3;



pub struct BodyParameters<T>
{
    pub mass: T,
}



pub struct InitialValue<T>
{
    pub position: Vector3<T>,
    pub velocity: Vector3<T>,
}



pub struct SimParameters<T>
{
    pub time_step: T,
}



pub struct BodyState<T>
{
    pub position: Vector3<T>,
    pub velocity: Vector3<T>,
}



pub trait Solver<T>
{
    fn solve(
        steps: usize,
        params: SimParameters<T>,
        initial_value: InitialValue<T>,
    ) -> Vec<BodyState<T>>;
}

use hamiltonian_solver::{
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::HamiltonianIntegrator,
    solver::{
        SimParameters,
        solve,
    },
};
use nalgebra::RealField;



pub fn relative_error<T: RealField + Copy>(expected: T, measured: T) -> T
{
    ((expected - measured) / expected).abs()
}



pub fn root_mean_square<T: RealField + Copy, I: Iterator<Item = T>>(data: I, invariant: T) -> T
{
    let mut count = T::zero();
    let mut acc = T::zero();

    for d in data
    {
        let e = d - invariant;
        acc += e * e;
        count += T::one();
    }

    (acc / count).sqrt()
}



pub type NT = f64;



#[derive(Debug)]
pub struct SeriesParams<T, const N: usize, H: HamiltonianSystem<NT, N>>
{
    pub initial_value: PhaseState<T, N>,
    pub end_time: T,
    pub system: H,
    pub num_points: usize,
}



pub fn dt_series<H, I, G>(
    dts: &[NT],
    params: &SeriesParams<NT, 4, H>,
    integrator: &I,
    point_generator: &G,
    name: &'static str,
) -> Vec<(String, Vec<(NT, NT)>)>
where
    H: HamiltonianSystem<NT, 4>,
    I: HamiltonianIntegrator<NT, 4>,
    G: Fn(&PhaseState<NT, 4>) -> Option<(NT, NT)>,
{
    // let invariant = equation.invariant(initial_value);
    let mut series = vec![];
    for &dt in dts
    {
        let steps = (params.end_time / dt) as usize;

        println!("Starting {dt} {name}");
        let result = solve(
            steps,
            &params.initial_value,
            &SimParameters { time_step: dt },
            integrator,
            &params.system,
        );

        let skip = (result.state_history.len() / params.num_points).max(1);

        let points: Vec<(NT, NT)> = result
            .state_history
            .iter()
            .step_by(skip)
            .map_while(point_generator)
            .collect();

        let rms = root_mean_square(points.iter().map(|p| p.1), 0.0);

        println!(
            "Finished {dt} {name}, RMS: {rms}, points plotted: {}, last point: {:?}, last state: {:?}, integration steps: {}, plot skip length: {skip}",
            points.len(),
            points.last(),
            result.state_history.last(),
            result.state_history.len(),
        );

        series.push((format!("{} {}", dt, name), points));
    }

    series
}

use hamiltonian_solver::{
    equation::Equation,
    integrator::Integrator,
    solver::{
        BodyState,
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



type NT = f64;



pub fn dt_series<E: Equation<NT>, I: Integrator<NT>>(
    dts: &[NT],
    initial_value: &BodyState<NT>,
    time: NT,
    time_scale: NT,
    num_points: usize,
    integrator: &I,
    equation: &E,
    name: &str,
) -> Vec<(String, Vec<(NT, NT)>)>
{
    let invariant = equation.invariant(initial_value);
    let mut series = vec![];
    for &dt in dts
    {
        let steps = (time / dt) as usize;
        let skip = (steps / num_points).max(1);

        println!("Starting {dt} {name}");
        let points: Vec<(NT, NT)> = solve(
            steps,
            initial_value,
            &SimParameters { time_step: dt },
            integrator,
            equation,
        )
        .state_history
        .iter()
        .step_by(skip)
        .map_while(|s| {
            if s.position.x < 200.0
            {
                Some((
                    s.position.x * s.position.y.sin(),
                    s.position.x * s.position.y.cos(),
                ))
                // (
                //     s.time / time_scale,
                //     relative_error(invariant, equation.invariant(s)),
                // )
            }
            else
            {
                None
            }
        })
        .collect();

        let rms = root_mean_square(points.iter().map(|p| p.1), 0.0);

        series.push((format!("{} {}", dt, name), points));

        println!("Finished {dt} {name}, RMS: {rms}");
    }

    series
}

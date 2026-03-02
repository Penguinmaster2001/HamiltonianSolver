use hamiltonian_solver::{
    equation::newtonian::NewtonianEquation,
    solver::{
        BodyState,
        SimParameters,
        solve,
    },
};
use nalgebra::vector;
use plotting::colors::spectrum::Spectrum;



fn main()
{
    let equation = NewtonianEquation::new(100.0);
    let initial_value = BodyState {
        position: [0.0, 100.0, 0.0].into(),
        velocity: [0.5, 0.0, 0.0].into(),
        time: 0.0,
    };

    let dts = [
        0.001, 0.005, 0.01, 0.05, 0.1, 0.5, 1.0, 5.0, 10.0, 50.0, 100.0, 500.0,
    ];
    let mut series = Vec::with_capacity(dts.len());

    for dt in dts
    {
        println!("Starting {dt}");
        let points = solve(
            10_000,
            &SimParameters { time_step: dt },
            &equation,
            &initial_value,
        )
        .iter()
        .map(|s| (s.position.x, s.position.y))
        .collect();
        series.push((format!("{}", dt), points));
        println!("Finished {dt}");
    }

    let spectrum = Spectrum::from_linear_srgb(&[
        vector!(0.0, 0.0, 1.0),
        vector!(0.0, 1.0, 0.0),
        vector!(1.0, 0.0, 0.0),
    ]);

    println!("Plotting");
    plotting::plot_multiple(series, &spectrum).unwrap();
}

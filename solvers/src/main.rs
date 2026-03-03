use hamiltonian_solver::{
    equation::{
        Equation,
        newtonian::NewtonianEquation,
    },
    solver::{
        BodyState,
        SimParameters,
        solve,
    },
};
use nalgebra::vector;
use plotting::colors::spectrum::Spectrum;
use solvers::analysis::{
    self,
    root_mean_square,
};



fn main()
{
    let equation = NewtonianEquation::new(100.0);
    let initial_value = BodyState {
        position: [0.0, 100.0, 0.0].into(),
        velocity: [0.5, 0.0, 0.0].into(),
        time: 0.0,
    };

    let dts = [0.01, 0.05, 0.1, 0.5, 1.0, 5.0, 10.0];
    let mut series = Vec::with_capacity(dts.len());

    let expected_energy = equation.total_energy(&initial_value);

    for dt in dts
    {
        println!("Starting {dt}");
        let points: Vec<(f64, f64)> = solve(
            (2000.0 / dt) as usize,
            &SimParameters { time_step: dt },
            &equation,
            &initial_value,
        )
        .iter()
        .map(|s| {
            (
                s.time,
                analysis::relative_error(expected_energy, equation.total_energy(s)),
            )
        })
        .collect();

        let rms = root_mean_square(points.iter().map(|p| p.1), 0.0);

        series.push((format!("{}", dt), points));

        println!("Finished {dt}, RMS: {rms}");
    }

    let spectrum = Spectrum::from_linear_srgb(&[
        vector!(0.0, 0.0, 1.0),
        vector!(0.0, 1.0, 0.0),
        vector!(1.0, 0.0, 0.0),
    ]);

    println!("Plotting");
    plotting::plot_multiple(&series, &spectrum).unwrap();
}

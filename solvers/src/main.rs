use hamiltonian_solver::{
    equation::{
        Equation,
        newtonian::NewtonianEquation,
    },
    integrator::{
        euler::EulerIntegrator,
        rk4::Rk4Integrator,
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
use std::f32;



fn main()
{
    let equation = NewtonianEquation::new(100.0);
    let initial_value = BodyState {
        position: [0.0, 50.0, 0.0].into(),
        velocity: [0.771348221313, 0.0, 0.0].into(),
        time: 0.0,
    };
    let integrator = EulerIntegrator::new();

    let dts = [0.001, 0.1, 1.0];
    let mut series = Vec::with_capacity(dts.len());

    let expected_energy = equation.total_energy(&initial_value);

    for dt in dts
    {
        let steps = (10000.0 / dt) as usize;
        let skip = (steps / 10_000).max(1);

        println!("Starting {dt}");
        let points: Vec<(f32, f32)> = solve(
            steps,
            &initial_value,
            &SimParameters { time_step: dt },
            &integrator,
            &equation,
        )
        .state_history
        .iter()
        .map(|s| {
            // (s.position.x, s.position.y)
            (
                s.time,
                analysis::relative_error(expected_energy, equation.total_energy(s)),
            )
        })
        .step_by(skip)
        .collect();

        let rms = root_mean_square(points.iter().map(|p| p.1), 0.0);

        series.push((format!("{} Euler", dt), points));

        println!("Finished {dt} Euler, RMS: {rms}");
    }

    let integrator = Rk4Integrator::new();

    for dt in dts
    {
        let steps = (10000.0 / dt) as usize;
        let skip = (steps / 10_000).max(1);

        println!("Starting {dt}");
        let points: Vec<(f32, f32)> = solve(
            steps,
            &initial_value,
            &SimParameters { time_step: dt },
            &integrator,
            &equation,
        )
        .state_history
        .iter()
        .map(|s| {
            // (s.position.x, s.position.y)
            (
                s.time,
                analysis::relative_error(expected_energy, equation.total_energy(s)),
            )
        })
        .step_by(skip)
        .collect();

        let rms = root_mean_square(points.iter().map(|p| p.1), 0.0);

        series.push((format!("{} rk4", dt), points));

        println!("Finished {dt} rk4, RMS: {rms}");
    }

    let spectrum = Spectrum::from_srgb(&[
        vector!(0.0, 0.0, 1.0),
        vector!(0.0, f32::consts::FRAC_1_SQRT_2, f32::consts::FRAC_1_SQRT_2),
        vector!(0.0, 1.0, 0.0),
        vector!(f32::consts::FRAC_1_SQRT_2, f32::consts::FRAC_1_SQRT_2, 0.0),
        vector!(1.0, 0.0, 0.0),
        vector!(f32::consts::FRAC_1_SQRT_2, 0.0, f32::consts::FRAC_1_SQRT_2),
    ]);

    println!("Plotting");
    plotting::plot_multiple(&series, &spectrum, (1.0, 100.0)).unwrap();
}

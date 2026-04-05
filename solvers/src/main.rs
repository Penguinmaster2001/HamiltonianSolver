use hamiltonian_solver::{
    equation::{
        Equation,
        newtonian::NewtonianEquation,
    },
    integrator::euler::EulerIntegrator,
    solver::{
        BodyState,
        SimParameters,
        Solver,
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

    let solver = Solver::new(equation, integrator);

    let dts = [0.001, 0.1, 1.0, 2.0, 10.0];
    let mut series = Vec::with_capacity(dts.len());

    let expected_energy = solver.equation.total_energy(&initial_value);

    for dt in dts
    {
        let steps = (1000.0 / dt) as usize;
        let skip = (steps / 10_000).max(1);

        println!("Starting {dt}");
        let points: Vec<(f32, f32)> = solver
            .solve(steps, &initial_value, &SimParameters { time_step: dt })
            .state_history
            .iter()
            .map(|s| {
                // (s.position.x, s.position.y)
                (
                    s.time,
                    10.0 * analysis::relative_error(
                        expected_energy,
                        solver.equation.total_energy(s),
                    ),
                )
            })
            .step_by(skip)
            .collect();

        let rms = root_mean_square(points.iter().map(|p| p.1), 0.0);

        series.push((format!("{}", dt), points));

        println!("Finished {dt}, RMS: {rms}");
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
    plotting::plot_multiple(&series, &spectrum).unwrap();
}

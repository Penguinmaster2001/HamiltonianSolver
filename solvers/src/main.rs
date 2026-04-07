use hamiltonian_solver::{
    equation::{
        general_relativity::GrEquation,
        schwarzschild::Schwarzschild,
    },
    integrator::{
        euler::EulerIntegrator,
        rk4::Rk4Integrator,
        velocity_verlet_integrator::VelocityVerletIntegrator,
    },
    solver::BodyState,
};
use nalgebra::vector;
use plotting::colors::spectrum::Spectrum;
use solvers::analysis::dt_series;
use std::f32;



fn main()
{
    // let equation = NewtonianEquation::new(100.0);
    let equation = GrEquation::new(Schwarzschild::new(1.0));
    let initial_value = BodyState {
        position: [5.0, 0.0, 0.0].into(),
        velocity: [0.0, 0.01, 0.0].into(),
        time: 0.0,
    };

    let time = 100.0;
    let points = 500_000;
    let time_scale = 100.0;
    let dts = [0.01]; // [0.1, 1.0, 2.0, 5.0, 10.0];
    let mut series = vec![];

    series.append(&mut dt_series(
        &dts,
        &initial_value,
        time,
        time_scale,
        points,
        &EulerIntegrator::new(),
        &equation,
        "Euler",
    ));

    // series.append(&mut dt_series(
    //     &dts,
    //     &initial_value,
    //     time,
    //     time_scale,
    //     points,
    //     &Rk4Integrator::new(),
    //     &equation,
    //     "Rk4",
    // ));

    // series.append(&mut dt_series(
    //     &dts,
    //     &initial_value,
    //     time,
    //     time_scale,
    //     points,
    //     &VelocityVerletIntegrator::new(),
    //     &equation,
    //     "Vv",
    // ));

    let spectrum = Spectrum::from_srgb(&[
        vector!(0.0, 0.0, 1.0),
        vector!(0.0, f32::consts::FRAC_1_SQRT_2, f32::consts::FRAC_1_SQRT_2),
        vector!(0.0, 1.0, 0.0),
        vector!(f32::consts::FRAC_1_SQRT_2, f32::consts::FRAC_1_SQRT_2, 0.0),
        vector!(1.0, 0.0, 0.0),
        vector!(f32::consts::FRAC_1_SQRT_2, 0.0, f32::consts::FRAC_1_SQRT_2),
    ]);

    println!("Plotting");
    // plotting::plot_multiple(&series, &spectrum, (1.0, 1000.0)).unwrap();
    plotting::plot_multiple(&series, &spectrum, (1.0, 1.0)).unwrap();
}

use hamiltonian_solver::{
    equation::{
        general_relativity::GrHamiltonian,
        schwarzschild::Schwarzschild,
    },
    hamiltonian_system::{
        HamiltonianSystem,
        PhaseState,
    },
    integrator::{
        euler::HamiltonianEulerIntegrator,
        implicit_midpoint_integrator::ImplicitMidpointIntegrator,
        rk4::HamiltonianRk4Integrator,
    },
    solver::SeriesParams,
};
use nalgebra::{
    RealField,
    vector,
};
use plotting::colors::spectrum::Spectrum;
use solvers::analysis::dt_series;
use std::f32::consts::FRAC_1_SQRT_2;



#[allow(unused)]
fn identity<T, const N: usize, H>(
    state: &PhaseState<T, N>,
    _params: &SeriesParams<T, N, H>,
) -> Option<PhaseState<T, N>>
where
    T: Copy,
    H: HamiltonianSystem<T, N>,
{
    Some(*state)
}



#[allow(unused)]
fn cartesian_point<T, const N: usize, H>(
    state: &PhaseState<T, N>,
    _params: &SeriesParams<T, N, H>,
) -> Option<(T, T)>
where
    T: RealField + Copy,
    H: HamiltonianSystem<T, N>,
{
    if true
    {
        let (sin, cos) = state.q[3].sin_cos();
        let point = (state.q[1] * sin, state.q[1] * cos);
        Some(point)
    }
    else
    {
        None
    }
}



// method,dt,step,tau,r,phi,x,y,H,H_err,p_t,p_phi
#[allow(unused)]
fn flatten<T, const N: usize, H>(
    state: &PhaseState<T, N>,
    params: &SeriesParams<T, N, H>,
) -> Option<String>
where
    T: RealField + Copy,
    H: HamiltonianSystem<T, N>,
{
    if true
    {
        let (sin, cos) = state.q[3].sin_cos();
        let tau = state.q[0];
        let r = state.q[1];
        let phi = state.q[3];
        let x = r * cos;
        let y = r * sin;
        let invariants = params.system.invariants(state);

        Some(format!(
            "{tau},{r},{phi},{x},{y},{}",
            invariants
                .iter()
                .map(|(_, v)| format!("{v}"))
                .collect::<Vec<_>>()
                .join(",")
        ))
    }
    else
    {
        None
    }
}



type Precision = f64;



fn main()
{
    // let dts = [0.1];
    // let dts = [0.1];
    let dts = [0.01];
    let mut series = vec![];

    let rs = 2.0;
    // let (q0, p0) = schwarzschild_initial_conditions(rs, 6.2, 3.8, 0.0);
    // let (q0, p0) = schwarzschild_initial_conditions(rs, 6.0, 4.0, 0.0);

    let q0 = vector![0.0, 6.0, Precision::frac_pi_2(), 0.0];
    let p0 = vector![-2.0 * 2.0_f64.sqrt() / 3.0, 0.0, 0.0, 2.0 * 3.0_f64.sqrt()];

    let metric = Schwarzschild::new(rs);
    // let initial_value = PhaseState {
    //     q: q0,
    //     p: p0,
    //     t: 0.0,
    // };
    let initial_value = PhaseState::circular_orbit(10.0, &metric).unwrap();

    println!("{initial_value:?}");
    println!(
        "{:?}",
        PhaseState {
            q: q0,
            p: p0,
            t: 0.0,
        }
    );
    let params = SeriesParams {
        initial_value,
        end_time: 10_000.0,
        system: GrHamiltonian::new(metric),
        num_points: Some(10_000),
    };

    println!("Params: {params:?}");

    series.append(&mut vec![(
        "R_S".to_string(),
        (0..=100)
            .map(|n| {
                let (sin, cos) = (n as Precision * (Precision::two_pi() / 100.0)).sin_cos();

                (2.0 * cos, 2.0 * sin)
            })
            .collect(),
    )]);

    // series.append(&mut dt_series(
    //     &dts,
    //     &params,
    //     &HamiltonianEulerIntegrator::new(),
    //     &cartesian_point,
    //     "Euler",
    // ));

    series.append(&mut dt_series(
        &dts,
        &params,
        &HamiltonianRk4Integrator::new(),
        &cartesian_point,
        "Rk4",
    ));

    series.append(&mut dt_series(
        &dts,
        &params,
        &ImplicitMidpointIntegrator::new(1e-12, 100, HamiltonianEulerIntegrator::new()),
        &cartesian_point,
        "Mid",
    ));

    let spectrum = Spectrum::from_srgb(&[
        vector!(0.0, 0.0, 1.0),
        vector!(0.0, FRAC_1_SQRT_2, FRAC_1_SQRT_2),
        vector!(0.0, 1.0, 0.0),
        vector!(FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0),
        vector!(1.0, 0.0, 0.0),
        vector!(FRAC_1_SQRT_2, 0.0, FRAC_1_SQRT_2),
    ]);

    println!("Plotting");
    plotting::plot_multiple(&series, &spectrum, (1.0, 1.0)).unwrap();
}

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
};
use nalgebra::{
    RealField,
    Vector4,
    vector,
};
use plotting::colors::spectrum::Spectrum;
use solvers::analysis::{
    NT,
    SeriesParams,
    dt_series,
};
use std::{
    f32,
    f64::{
        self,
        consts::TAU,
    },
};



fn schwarzschild_initial_conditions(rs: NT, r0: NT, l: NT, pr0: NT) -> (Vector4<NT>, Vector4<NT>)
{
    let f = 1.0 - rs / r0;

    let h_kin = f * pr0 * pr0 / 2.0 + l * l / (2.0 * r0 * r0);
    let pt_corrected = -(2.0 * (h_kin + 0.5) * f).sqrt();

    let q = vector![0.0, r0, f64::consts::FRAC_PI_2, 0.0];
    let p = vector![pt_corrected, pr0, 0.0, l];

    (q, p)
}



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



fn main()
{
    // let dts = [0.1];
    let dts = [0.1];
    let mut series = vec![];

    let rs = 2.0;
    let (q0, p0) = schwarzschild_initial_conditions(rs, 100.0, 5.0, 0.0);
    // let (q0, p0) = schwarzschild_initial_conditions(rs, 6.0, 4.0, 0.0);

    // let q0 = vector![0.0, 6.0, FRAC_PI_2, 0.0];
    // let p0 = vector![-2.0 * SQRT_2 / 3.0, 0.0, 0.0, 2.0 * 3.0_f64.sqrt()];
    let params = SeriesParams {
        initial_value: PhaseState {
            q: q0,
            p: p0,
            t: 0.0,
        },
        end_time: 100_000.0,
        system: GrHamiltonian::new(Schwarzschild::new(rs)),
        num_points: Some(100_000),
    };

    println!("Params: {params:?}");

    series.append(&mut vec![(
        "R_S".to_string(),
        (0..=100)
            .map(|n| {
                let (sin, cos) = (n as f64 * (TAU / 100.0)).sin_cos();

                (2.0 * cos, 2.0 * sin)
            })
            .collect(),
    )]);

    series.append(&mut dt_series(
        &dts,
        &params,
        &HamiltonianEulerIntegrator::new(),
        &cartesian_point,
        "Euler",
    ));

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
        &ImplicitMidpointIntegrator::new(1e-12, 10000, HamiltonianRk4Integrator::new()),
        &cartesian_point,
        "Mid",
    ));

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

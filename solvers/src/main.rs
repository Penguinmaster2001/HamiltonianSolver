use hamiltonian_solver::{
    equation::newtonian::NewtonianEquation,
    solver::{
        BodyState,
        SimParameters,
        solve,
    },
};



fn main()
{
    let equation = NewtonianEquation::new(100.0);
    let sim_params = SimParameters { time_step: 0.01 };
    let initial_value = BodyState {
        position: [0.0, 100.0, 0.0].into(),
        velocity: [0.5, 0.0, 0.0].into(),
        time: 0.0,
    };

    let states = solve(100_000, &sim_params, &equation, &initial_value);

    plotting::plot(
        states
            .iter()
            .map(|s| (s.position.x, s.position.y))
            .collect(),
    )
    .unwrap();
}

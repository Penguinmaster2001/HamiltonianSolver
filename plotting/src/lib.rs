use crate::colors::spectrum::Spectrum;
use nalgebra::Vector3;
use plotters::prelude::*;



pub mod colors;
pub mod data_output;



pub fn plot(points: Vec<(f64, f64)>) -> Result<(), Box<dyn std::error::Error>>
{
    let root = BitMapBackend::new("plots/0.png", (2048, 8192)).into_drawing_area();
    root.fill(&WHITE)?;

    let mut chart = ChartBuilder::on(&root)
        .caption("y=x^2", ("sans-serif", 50).into_font())
        .margin(5)
        .x_label_area_size(30)
        .y_label_area_size(30)
        .build_cartesian_2d(-100.0f64..100.0f64, -100.0f64..100.0f64)?;

    chart.configure_mesh().draw()?;

    chart
        .draw_series(LineSeries::new(points, &RED))?
        .label("y = x^2")
        .legend(|(x, y)| PathElement::new(vec![(x, y), (x + 20, y)], RED));

    chart
        .configure_series_labels()
        .background_style(WHITE.mix(0.8))
        .border_style(BLACK)
        .draw()?;

    root.present()?;

    Ok(())
}



pub fn plot_multiple<T: Into<f64> + Copy>(
    series: &[(String, Vec<(T, T)>)],
    spectrum: &Spectrum,
    scale: (T, T),
) -> Result<(), Box<dyn std::error::Error>>
{
    let series: Vec<(String, Vec<(f64, f64)>)> = series
        .iter()
        .map(|(s, v)| {
            (
                s.clone(),
                v.iter().map(|(x, y)| ((*x).into(), (*y).into())).collect(),
            )
        })
        .collect();

    let (min_x, max_x, min_y, max_y) = series.iter().flat_map(|(_, coords)| coords.iter()).fold(
        (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ),
        |(min_x, max_x, min_y, max_y), &(x, y)| {
            (min_x.min(x), max_x.max(x), min_y.min(y), max_y.max(y))
        },
    );

    let long_resolution = 2 * 2048;
    let (len_x, len_y) = (max_x - min_x, max_y - min_y);
    let size = if len_x > len_y
    {
        (
            long_resolution,
            (long_resolution as f64 * len_y / len_x) as _,
        )
    }
    else
    {
        (
            (long_resolution as f64 * len_x / len_y) as _,
            long_resolution,
        )
    };

    let size = (
        (scale.0.into() * size.0 as f64) as _,
        (scale.1.into() * size.1 as f64) as _,
    );

    let root = SVGBackend::new("plots/0.svg", size).into_drawing_area();
    root.fill(&WHITE)?;

    let mut chart = ChartBuilder::on(&root)
        .caption("Multiple", ("sans-serif", 50).into_font())
        .margin(5)
        .x_label_area_size(30)
        .y_label_area_size(30)
        .build_cartesian_2d(min_x..max_x, min_y..max_y)?;

    chart.configure_mesh().draw()?;

    for (i, (name, points)) in series.iter().enumerate()
    {
        let color =
            vector3_to_rgba_color(&spectrum.sample_linear_srgb(i as f32 / series.len() as f32));
        let series_style = color.to_rgba(); // Ensure the color is cloned for each use
        chart
            .draw_series(LineSeries::new(points.clone(), series_style))?
            .label(name.clone()) // Clone the name to ensure it lives long enough
            .legend(move |(x, y)| PathElement::new(vec![(x, y), (x + 20, y)], color));
    }

    chart
        .configure_series_labels()
        .background_style(WHITE.mix(0.8))
        .border_style(BLACK)
        .draw()?;

    root.present()?;

    Ok(())
}



fn vector3_to_rgba_color(v: &Vector3<f32>) -> RGBAColor
{
    let v = u8::MAX as f32 * v;
    RGBAColor(v.x as u8, v.y as u8, v.z as u8, 1.0)
}

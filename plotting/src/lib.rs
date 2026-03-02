use crate::colors::spectrum::Spectrum;
use nalgebra::Vector3;
use plotters::prelude::*;



pub mod colors;



pub fn plot(points: Vec<(f64, f64)>) -> Result<(), Box<dyn std::error::Error>>
{
    let root = BitMapBackend::new("plots/0.png", (1080, 1080)).into_drawing_area();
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



pub fn plot_multiple(
    series: Vec<(String, Vec<(f64, f64)>)>,
    spectrum: &Spectrum,
) -> Result<(), Box<dyn std::error::Error>>
{
    let root = SVGBackend::new("plots/0.svg", (1080, 1080)).into_drawing_area();
    root.fill(&WHITE)?;

    let mut chart = ChartBuilder::on(&root)
        .caption("Multiple", ("sans-serif", 50).into_font())
        .margin(5)
        .x_label_area_size(30)
        .y_label_area_size(30)
        .build_cartesian_2d(-120.0f64..120.0f64, -120.0f64..120.0f64)?;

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

use std::{fmt::Debug, io::Write, sync::Arc};

use image::GrayImage;
use rayon::prelude::*;
use threshold_aa::*;

use crate::{
    area_quality::{DataSource, Synthetic},
    edges::find_edges,
};
use clap::{Parser, Subcommand};

mod area_quality;
mod edges;

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Cli {
    #[command(subcommand)]
    command: Option<Commands>,
}

#[derive(Subcommand)]
enum Commands {
    /// Applies various thresholding strategies to predefined images and
    /// outputs the results in `output/` directory.
    Images,

    /// Measures the quality of the area strategies and outputs the results in
    /// `quality.md`.
    Quality,

    /// Create an image `kernel.png` which contains the given bilinear kernel.
    ///
    /// Kernel values are expected to be in the range 0-1. If a threshold is
    /// given, the kernel will be rendered as a binary image.
    ///
    /// ## Example
    ///
    /// ```bash
    /// [exe] kernel 0.0 0.33333 0.72 0.595 --threshold 0.5
    /// ```
    Kernel {
        /// Top left corner value.
        x0y0: f32,
        /// Top right corner value.
        x1y0: f32,
        /// Bottom left corner value.
        x0y1: f32,
        /// Bottom right corner value.
        x1y1: f32,
        /// The threshold value to use. If no value is specified, no threshold
        /// will be applied.
        #[arg(short, long)]
        threshold: Option<f32>,
        /// The width and height of the output image.
        #[arg(long, default_value_t = 1000)]
        size: u32,
    },
}

fn main() {
    let cli = Cli::parse();

    match cli.command {
        Some(Commands::Images) => {
            test_image(&get_flower_image(), "flower", false);
            test_image(&get_image("at.png"), "at", false);
            test_image(&get_image("line.png"), "line", false);
        }

        Some(Commands::Quality) => {
            measure_quality(false);
        }

        Some(Commands::Kernel {
            x0y0,
            x1y0,
            x0y1,
            x1y1,
            threshold,
            size,
        }) => {
            let k = Bilinear {
                x0y0,
                x1y0,
                x0y1,
                x1y1,
            };
            render_kernel(k, size, size, threshold)
                .save("kernel.png")
                .unwrap();
        }
        None => debug(),
    }
}

fn debug() {
    // This function is used to debug the code.
    // It can be used to print debug information or to test specific functionality.
    println!("(debug)");

    let k = Bilinear {
        x0y0: 0.07450981,
        x1y0: 0.1882353,
        x0y1: 0.4117647,
        x1y1: 0.5264706,
    };

    let threshold = 128.0 / 255.0;
    let area = ExactArea.get_area(k, threshold);
    println!("Area: {:.3}%", area * 100.0);
    println!(
        "Ref Area: {:.3}%",
        ReferenceArea.get_area(k, threshold) * 100.0
    );
}

fn test_image(image: &GrayImage, name: &str, all: bool) {
    struct Config<'a> {
        image: &'a GrayImage,
        name: &'a str,
        threshold: u8,
        reference: GrayImage,
    }
    impl<'a> Config<'a> {
        fn new(image: &'a GrayImage, name: &'a str, threshold: u8) -> Self {
            // create reference image
            let mut reference = image.clone();
            threshold_edges(image, &mut reference, threshold, ReferenceArea);

            Config {
                image,
                name,
                threshold,
                reference,
            }
        }

        fn save(&self, output: &GrayImage, suffix: &str) {
            let dir = format!("output/{}", self.name);
            // Ensure the output directory exists
            std::fs::create_dir_all(&dir).unwrap();

            // Save the output image
            output.save(format!("{dir}/{suffix}.png")).unwrap();
        }
        fn save_diff(&self, output: &GrayImage, suffix: &str) {
            self.save(output, suffix);

            let scale = 16;
            let mut diff = self.reference.clone();
            for (a, b) in diff.iter_mut().zip(output.iter()) {
                *a = a.abs_diff(*b).saturating_mul(scale);
            }
            self.save(&diff, &format!("{suffix} diff{scale}x"));
        }

        fn no_aa(&self) {
            let mut output = self.image.clone();
            threshold_no_aa(self.image, &mut output, self.threshold);
            self.save(&output, "no_aa");
        }
        fn reference(&self) {
            self.save(&self.reference, "ref");
        }
        fn resize(&self, scale: u32) {
            let mut output = self.image.clone();
            threshold_resize(self.image, &mut output, self.threshold, scale);
            self.save(&output, &format!("resize {scale}00"));
        }
        fn interp_full(&self, strategy: impl AreaStrategy + Debug) {
            let mut output = self.image.clone();
            threshold_interp_full(self.image, &mut output, self.threshold, strategy);
            self.save(&output, &format!("interp {strategy:?}x4"));
        }
        fn edges(&self, strategy: impl AreaStrategy + Debug) {
            let mut output = self.image.clone();
            threshold_edges(self.image, &mut output, self.threshold, strategy);
            self.save_diff(&output, &format!("edges {strategy:?}x4"));
        }
    }

    let config = Config::new(image, name, 128);

    config.no_aa();
    config.reference();

    if all {
        config.resize(8);
        config.interp_full(PointSampler::<4>);
    }

    config.edges(PointSampler::<1>);
    config.edges(PointSampler::<2>);
    config.edges(PointSampler::<4>);
    config.edges(PointSampler::<8>);
    config.edges(PointSampler::<16>);

    config.edges(LineSampler::<1>);
    config.edges(LineSampler::<2>);
    config.edges(LineSampler::<4>);
    config.edges(LineSampler::<8>);

    let (edges, edge_ratio) = render_edges(config.image, config.threshold);
    config.save(
        &edges,
        &format!("threshold edges ({:.2}%)", edge_ratio * 100.0),
    );
}

fn measure_quality(silent: bool) {
    type UnitOfWork = Box<dyn FnOnce() -> Row + Send + Sync>;
    struct DataSet {
        data_sources: Vec<(&'static str, Arc<dyn DataSource + Send + Sync>)>,
        table: comfy_table::Table,
    }
    impl DataSet {
        fn new(data_sources: Vec<(&'static str, Arc<dyn DataSource + Send + Sync>)>) -> Self {
            let mut header: Vec<&str> = vec!["Method"];
            header.extend(data_sources.iter().map(|(name, _)| *name));

            let mut table = comfy_table::Table::new();
            table.load_preset(comfy_table::presets::ASCII_MARKDOWN);
            table.set_header(header);

            DataSet {
                data_sources,
                table,
            }
        }

        fn measure<S: AreaStrategy + Debug + Send + Sync + 'static>(
            &self,
            strategy: S,
        ) -> UnitOfWork {
            let sources = self.data_sources.clone();

            Box::new(move || {
                print!("Measuring {strategy:?}...                \r");
                std::io::stdout().flush().unwrap();

                let mut row = vec![format!("{strategy:?}")];
                for (name, data_source) in sources {
                    let r = area_quality::measure(&*data_source, strategy);
                    // if std::any::TypeId::of::<S>() == std::any::TypeId::of::<ExactArea>() {
                    //     println!(
                    //         "{strategy:?}@{name}: max: {:.6} | {:?}",
                    //         r.max_error.0, r.max_error.1
                    //     );
                    // }
                    row.push(format!("{:.2} ({:.4})", r.psnr, r.max_error.0));
                }
                Row(row)
            })
        }
        fn sep(&self) -> UnitOfWork {
            let cols = self.data_sources.len() + 1;
            Box::new(move || Row(vec![String::new(); cols]))
        }

        fn add(&mut self, row: Row) {
            self.table.add_row(row.0);
        }
    }
    struct Row(Vec<String>);

    let mut m = DataSet::new(vec![
        ("syn", Arc::new(Synthetic)),
        ("flower", Arc::new(get_flower_image())),
        ("at", Arc::new(get_image("at.png"))),
    ]);

    let work = vec![
        m.measure(PointSampler::<1>),
        m.measure(PointSampler::<2>),
        m.measure(PointSampler::<4>),
        m.measure(PointSampler::<8>),
        m.measure(PointSampler::<16>),
        m.sep(),
        m.measure(LineSampler::<1>),
        m.measure(LineSampler::<2>),
        m.measure(LineSampler::<4>),
        m.measure(LineSampler::<8>),
        m.sep(),
        m.measure(LineSamplerBase::<1>),
        m.measure(LineSamplerBase::<2>),
        m.measure(LineSamplerBase::<4>),
        m.measure(LineSamplerBase::<8>),
        m.sep(),
        m.measure(LineSamplerBaseRot::<1>),
        m.measure(LineSamplerBaseRot::<2>),
        m.measure(LineSamplerBaseRot::<4>),
        m.measure(LineSamplerBaseRot::<8>),
        m.sep(),
        m.measure(LineSamplerOptimal::<1>),
        m.measure(LineSamplerOptimal::<2>),
        m.measure(LineSamplerOptimal::<4>),
        m.measure(LineSamplerOptimal::<8>),
        m.sep(),
        m.measure(LineSamplerCPD::<1>),
        m.measure(LineSamplerCPD::<2>),
        m.measure(LineSamplerCPD::<4>),
        m.measure(LineSamplerCPD::<8>),
        m.sep(),
        m.measure(LineSamplerSAD::<1>),
        m.measure(LineSamplerSAD::<2>),
        m.measure(LineSamplerSAD::<4>),
        m.measure(LineSamplerSAD::<8>),
        m.sep(),
        m.measure(LineSamplerASD::<1>),
        m.measure(LineSamplerASD::<2>),
        m.measure(LineSamplerASD::<4>),
        m.measure(LineSamplerASD::<8>),
        m.sep(),
        m.measure(ExactArea),
    ];
    let rows: Vec<Row> = work.into_par_iter().map(|f| f()).collect();
    for row in rows {
        m.add(row);
    }

    let mut contents = String::new();
    contents.push_str("# Area quality\n\n");
    contents.push_str("Legend:\n");
    contents.push_str("- First number: PSNR in dB\n");
    contents.push_str("- Second number: max absolute error\n\n");
    contents.push_str(&m.table.to_string());

    let mut file = std::fs::File::create("quality.md").unwrap();
    file.write_all(contents.as_bytes()).unwrap();
    println!("Results written to quality.md");
    if !silent {
        println!("\n{contents}");
    }
}

fn render_edges(image: &GrayImage, threshold: u8) -> (GrayImage, f64) {
    let w = image.width() as usize;
    let h = image.height() as usize;

    let mut binary = image.clone();
    threshold_no_aa(image, &mut binary, threshold);
    let edges = find_edges(&binary, w, h);

    let mut output = GrayImage::new(image.width(), image.height());
    let data = output.as_mut();
    let mut count: u32 = 0;
    for y in 0..h {
        for x in 0..w {
            data[y * w + x] = if edges.is_edge(x, y) {
                count += 1;
                255
            } else {
                0
            };
        }
    }

    let ratio = count as f64 / (w * h) as f64;

    (output, ratio)
}

fn render_kernel(k: Bilinear, width: u32, height: u32, threshold: Option<f32>) -> GrayImage {
    let w = width as usize;
    let h = height as usize;

    if let Some(threshold) = threshold {
        println!(
            "Threshold area: {:.3}%",
            ReferenceArea.get_area(k, threshold) * 100.0
        );
    }

    let mut output = GrayImage::new(width, height);
    let data = output.as_mut();
    for y in 0..h {
        let y_f = (y as f32 + 0.5) / height as f32;
        for x in 0..w {
            let x_f = (x as f32 + 0.5) / width as f32;
            let p = if let Some(threshold) = threshold {
                // 4 samples per pixel (rotated grid supersampling)
                let samples = [
                    (0.125, 0.375),
                    (0.625, 0.125),
                    (0.875, 0.625),
                    (0.375, 0.875),
                ];
                let mut sum = 0;
                for (ox, oy) in samples {
                    sum += (k.sample(
                        (x as f32 + ox) / width as f32,
                        (y as f32 + oy) / height as f32,
                    ) >= threshold) as u32;
                }
                let count = samples.len() as u32;
                ((sum * 255 + count / 2) / count) as u8
            } else {
                (k.sample(x_f, y_f) * 255.0 + 0.5) as u8
            };
            data[y * w + x] = p;
        }
    }

    output
}

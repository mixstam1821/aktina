use aktina_app::{average, case::Case, config, config::Config, demo, driver, launch};

const HELP: &str = "\
aktina - solar and thermal radiation at the surface and top of the atmosphere, from netCDF data

USAGE
  aktina                          open the interface
  aktina run CONFIG.json          run a configuration here
  aktina start CONFIG.json [LOG]  run it in the background, log to a file
  aktina check CONFIG.json        open all inputs and report, without computing
  aktina template KIND            print a configuration: merra2, merra2-2d, era5, satellite, blank
  aktina average day FILES.nc     daily means of output files; also month or year
                                  [--out OUT.nc] [--partial]
  aktina case CASE.json [OUT]     one place with typed values; OUT is .csv or .nc
  aktina case-template            print a case
  aktina demo DIRECTORY           write a small invented data set and its configuration
  aktina --help | --version
";

fn run(args: &[String]) -> Result<(), String> {
    let arg = |i: usize| args.get(i).map(String::as_str).ok_or(format!("something is missing\n\n{HELP}"));
    match args.first().map(String::as_str) {
        None => {
            #[cfg(feature = "gui")]
            return aktina_app::gui::open();
            #[cfg(not(feature = "gui"))]
            print!("{HELP}");
        }
        Some("run") => {
            driver::run(Config::load(arg(1)?)?, |s| println!("{s}"))?;
        }
        Some("start") => {
            let c = arg(1)?;
            driver::Prepared::new(Config::load(c)?)?;
            let log = args.get(2).cloned().unwrap_or(format!("{}.log", c.trim_end_matches(".json")));
            println!("process {} started, progress in {log}", launch::detached(c, &log)?);
        }
        Some("check") => print!("{}", driver::Prepared::new(Config::load(arg(1)?)?)?.report()),
        Some("template") => print!("{}", config::template(arg(1)?)?.to_json()),
        Some("average") => println!("{}", average::command(&args[1..])?),
        Some("case-template") => print!("{}", Case::default().to_json()),
        Some("case") => {
            let c = Case::load(arg(1)?)?;
            let rows = c.run()?;
            match args.get(2) {
                Some(p) => c.save(&rows, p)?,
                None => print!("{}", c.csv(&rows)),
            }
        }
        Some("demo") => println!("wrote {}", demo::write(arg(1)?)?),
        Some("-h" | "--help") => print!("{HELP}"),
        Some("-V" | "--version") => println!("aktina {}", env!("CARGO_PKG_VERSION")),
        Some(x) => return Err(format!("unknown command '{x}'\n\n{HELP}")),
    }
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let Err(e) = run(&args) {
        eprintln!("FAILED: {e}");
        std::process::exit(1);
    }
}

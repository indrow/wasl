//! Coarse Rust/C++ bridge for case loading and case-level operations.
//!
//! Configuration loading lives in `config`. FFI operations live in `ops`.

mod config;
mod ops;

#[cxx::bridge]
mod ffi {
    unsafe extern "C++" {
        include!("wasl-bridge/include/bridge.hpp");

        fn prepare_mesh(source_path: &str, output_path: &str) -> Result<String>;
        fn inspect_prepared_mesh(mesh_path: &str) -> Result<String>;
        fn inspect_checkpoint(checkpoint_path: &str) -> Result<String>;
        fn export_checkpoint(
            checkpoint_path: &str,
            mesh_path: &str,
            output_path: &str,
        ) -> Result<String>;
        fn prepare_mpi_run_directory(root_path: &str, effective_config: &str) -> Result<String>;
        fn run_scalar_advection_case(
            mesh_path: &str,
            output_path: &str,
            restart_path: &str,
            mpi: bool,
            dimensions: i32,
            polynomial_order: i32,
            velocity_x: f64,
            velocity_y: f64,
            angular_velocity: f64,
            rotation_center_x: f64,
            rotation_center_y: f64,
            cfl: f64,
            start_time: f64,
            end_time: f64,
            max_steps: u64,
            history_interval: u64,
            visualization_interval: u64,
            checkpoint_interval: u64,
            keep_checkpoints: u64,
            initial_default: f64,
            initial_sine: bool,
            initial_sine_amplitude: f64,
            intervals: &[f64],
            circles: &[f64],
            boundary_names: &[String],
            boundary_kinds: &[u8],
            boundary_values: &[f64],
        ) -> Result<String>;
        fn run_euler_case(
            mesh_path: &str,
            output_path: &str,
            restart_path: &str,
            mpi: bool,
            limiting: bool,
            sensor_threshold: f64,
            density_floor: f64,
            pressure_floor: f64,
            dimensions: i32,
            polynomial_order: i32,
            heat_capacity_ratio: f64,
            cfl: f64,
            start_time: f64,
            end_time: f64,
            max_steps: u64,
            history_interval: u64,
            visualization_interval: u64,
            checkpoint_interval: u64,
            keep_checkpoints: u64,
            regions: &[f64],
            boundary_names: &[String],
            boundary_kinds: &[u8],
            boundary_states: &[f64],
        ) -> Result<String>;
    }
}

pub use config::{
    effective_toml, load_case, Boundary, CheckpointOutput, Dg, EffectiveConfig, Equation, Flux,
    Interval, Limiting, Mesh, Output, Parallel, Quadrature, Region, Rotation, Run, Time,
    Visualization,
};
pub use ops::{
    check_prepared_mesh, check_run_support, create_run_directory, export_checkpoint,
    inspect_checkpoint, inspect_prepared_mesh, prepare_mesh, run_case,
};

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::{Path, PathBuf};

    fn tutorial() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../cases/tutorials/advection/line-pulse")
    }

    #[test]
    fn tutorial_is_checked_and_serialized_deterministically() {
        let config = load_case(&tutorial()).unwrap();
        let first = effective_toml(&config).unwrap();
        assert_eq!(first, effective_toml(&config).unwrap());
        assert!(first.contains("surface_order = 5"));
    }

    #[test]
    fn tutorial_is_supported_by_dispatch() {
        let config = load_case(&tutorial()).unwrap();
        assert!(check_run_support(&config).is_ok());
    }

    #[test]
    fn malformed_and_unsupported_fields_are_named() {
        let mut file: toml::Value = fs::read_to_string(tutorial().join("numerics.toml"))
            .unwrap()
            .parse()
            .unwrap();
        file["dg"]["polynomial_order"] = toml::Value::Integer(9);
        let directory = std::env::temp_dir().join("wasl-config-error-test");
        let _ = fs::remove_dir_all(&directory);
        fs::create_dir_all(directory.join("mesh")).unwrap();
        fs::create_dir_all(directory.join("initial")).unwrap();
        for name in ["case.toml", "physics.toml", "solver.toml"] {
            fs::copy(tutorial().join(name), directory.join(name)).unwrap();
        }
        fs::copy(
            tutorial().join("mesh/boundaries.toml"),
            directory.join("mesh/boundaries.toml"),
        )
        .unwrap();
        fs::copy(
            tutorial().join("initial/state.toml"),
            directory.join("initial/state.toml"),
        )
        .unwrap();
        fs::write(
            directory.join("numerics.toml"),
            toml::to_string(&file).unwrap(),
        )
        .unwrap();
        assert!(load_case(&directory)
            .unwrap_err()
            .contains("dg.polynomial_order"));

        fs::write(directory.join("numerics.toml"), "format_version = [").unwrap();
        assert!(load_case(&directory)
            .unwrap_err()
            .contains("includes.numerics"));

        fs::copy(
            tutorial().join("numerics.toml"),
            directory.join("numerics.toml"),
        )
        .unwrap();
        let mut physics: toml::Value = fs::read_to_string(tutorial().join("physics.toml"))
            .unwrap()
            .parse()
            .unwrap();
        physics["equation"]
            .as_table_mut()
            .unwrap()
            .remove("velocity");
        fs::write(
            directory.join("physics.toml"),
            toml::to_string(&physics).unwrap(),
        )
        .unwrap();
        assert!(load_case(&directory).unwrap_err().contains("velocity"));
        fs::remove_dir_all(directory).unwrap();
    }

    fn inflow_tutorial() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../cases/tutorials/advection/line-inflow")
    }

    fn inflow_variant(name: &str, file: &str, contents: &str) -> PathBuf {
        case_variant(&inflow_tutorial(), name, file, contents)
    }

    // A copy of a case with one file replaced.
    fn case_variant(case: &Path, name: &str, file: &str, contents: &str) -> PathBuf {
        let directory = std::env::temp_dir().join(format!("wasl-config-{name}"));
        let _ = fs::remove_dir_all(&directory);
        for sub in ["", "mesh", "initial"] {
            fs::create_dir_all(directory.join(sub)).unwrap();
        }
        for relative in [
            "case.toml",
            "physics.toml",
            "numerics.toml",
            "solver.toml",
            "mesh/boundaries.toml",
            "initial/state.toml",
        ] {
            fs::copy(case.join(relative), directory.join(relative)).unwrap();
        }
        fs::write(directory.join(file), contents).unwrap();
        directory
    }

    #[test]
    fn inflow_tutorial_is_checked_and_supported() {
        let config = load_case(&inflow_tutorial()).unwrap();
        assert!(check_run_support(&config).is_ok());
        assert!(effective_toml(&config).unwrap().contains("value = 1.0"));
    }

    #[test]
    fn inflow_values_are_validated_by_boundary_name() {
        let missing = inflow_variant(
            "missing",
            "mesh/boundaries.toml",
            "format_version = 1\n[boundaries.left]\ntype = \"inflow\"\n[boundaries.right]\ntype = \"outflow\"\n",
        );
        assert!(load_case(&missing)
            .unwrap_err()
            .contains("boundaries.left.value"));
        let misplaced = inflow_variant(
            "misplaced",
            "mesh/boundaries.toml",
            "format_version = 1\n[boundaries.left]\ntype = \"inflow\"\nvalue = 1.0\n[boundaries.right]\ntype = \"outflow\"\nvalue = 2.0\n",
        );
        assert!(load_case(&misplaced)
            .unwrap_err()
            .contains("boundaries.right.value"));
        for directory in [missing, misplaced] {
            fs::remove_dir_all(directory).unwrap();
        }
    }

    #[test]
    fn inflow_dispatch_requires_a_serial_1d_scalar_case() {
        let mpi = inflow_variant(
            "mpi",
            "solver.toml",
            &fs::read_to_string(inflow_tutorial().join("solver.toml"))
                .unwrap()
                .replace("type = \"none\"", "type = \"mpi\""),
        );
        assert!(check_run_support(&load_case(&mpi).unwrap())
            .unwrap_err()
            .contains("boundaries.left.type"));
        fs::remove_dir_all(mpi).unwrap();
    }

    fn sod_tutorial() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../cases/tutorials/euler/sod-shock-tube")
    }

    // Load a one-file variant of a case and return its error, if any.
    fn variant_error(case: &Path, name: &str, file: &str, contents: &str) -> Option<String> {
        let directory = case_variant(case, name, file, contents);
        let result = load_case(&directory).and_then(|config| check_run_support(&config));
        fs::remove_dir_all(directory).unwrap();
        result.err()
    }

    #[test]
    fn euler_inflow_requires_a_complete_primitive_state() {
        assert!(check_run_support(&load_case(&sod_tutorial()).unwrap()).is_ok());
        let boundaries = |left: &str| {
            format!("format_version = 1\n[boundaries.left]\n{left}\n[boundaries.right]\ntype = \"slip_wall\"\n")
        };
        let error = |name: &str, left: &str| {
            variant_error(
                &sod_tutorial(),
                name,
                "mesh/boundaries.toml",
                &boundaries(left),
            )
        };
        let state = "density = 1.0\nvelocity = [0.5]\npressure = 1.0";
        let complete = format!("type = \"inflow\"\n{state}");
        assert_eq!(error("euler-inflow", &complete), None);
        for (name, left) in [
            ("euler-inflow-stateless", "type = \"inflow\"".to_string()),
            ("euler-inflow-2d", complete.replace("[0.5]", "[0.5, 0.0]")),
            (
                "euler-outflow-state",
                format!("type = \"outflow\"\n{state}"),
            ),
        ] {
            assert!(error(name, &left).unwrap().contains("boundaries.left"));
        }
    }

    #[test]
    fn euler_sine_requires_a_1d_equation_and_a_positive_density() {
        let state = |value: &str| {
            format!("format_version = 1\nrepresentation = \"primitive\"\n[[regions]]\nname = \"wave\"\nwhere = \"sine\"\ndensity = 1.0\nvelocity = [1.0]\npressure = 1.0\n{value}\n[[regions]]\nname = \"background\"\nwhere = \"default\"\ndensity = 1.0\nvelocity = [1.0]\npressure = 1.0\n")
        };
        let file = "initial/state.toml";
        let error =
            |name: &str, value: &str| variant_error(&sod_tutorial(), name, file, &state(value));
        assert_eq!(error("sine", "value = 0.2"), None);
        assert!(error("sine-missing", "").unwrap().contains("value"));
        assert!(error("sine-vacuum", "value = 1.0")
            .unwrap()
            .contains("value"));

        let planar = case_variant(
            &sod_tutorial(),
            "sine-2d",
            file,
            &state("value = 0.2").replace("[1.0]", "[1.0, 0.0]"),
        );
        for (name, from, to) in [
            ("physics.toml", "dimensions = 1", "dimensions = 2"),
            ("numerics.toml", "modal_legendre", "modal_dubiner"),
        ] {
            let text = fs::read_to_string(planar.join(name)).unwrap();
            fs::write(planar.join(name), text.replace(from, to)).unwrap();
        }
        assert!(load_case(&planar).unwrap_err().contains("1D"));
        fs::remove_dir_all(planar).unwrap();
    }

    #[test]
    fn rotation_requires_2d_scalar_advection() {
        let physics = "format_version = 1\n[equation]\ntype = \"scalar_advection\"\ndimensions = 1\nvelocity = [0.0]\n[equation.rotation]\ncenter = [0.5, 0.5]\nangular_velocity = 1.0\n";
        assert!(
            variant_error(&tutorial(), "rotation-1d", "physics.toml", physics)
                .unwrap()
                .contains("equation.rotation")
        );
    }

    #[test]
    fn coarse_bridge_prepares_and_reads_a_line_mesh() {
        const MSH: &str = r#"$MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
3
0 2 "left"
0 3 "right"
1 1 "fluid"
$EndPhysicalNames
$Entities
2 1 0 0
1 0 0 0 1 2
2 1 0 0 1 3
1 0 0 0 1 0 0 1 1 2 1 -2
$EndEntities
$Nodes
2 2 1 2
0 1 0 1
1
0 0 0
0 2 0 1
2
1 0 0
$EndNodes
$Elements
1 1 1 1
1 1 1 1
1 1 2
$EndElements
"#;
        let directory = std::env::temp_dir().join("wasl-bridge-prepare-test");
        let _ = fs::remove_dir_all(&directory);
        fs::create_dir_all(&directory).unwrap();
        let source = directory.join("source.msh");
        let prepared = directory.join("prepared.h5");
        fs::write(&source, MSH).unwrap();
        assert_eq!(
            prepare_mesh(&source, &prepared).unwrap(),
            "prepared 1 elements"
        );
        assert_eq!(
            inspect_prepared_mesh(&prepared).unwrap(),
            "1D mesh with 1 elements"
        );
        fs::remove_dir_all(directory).unwrap();
    }
}

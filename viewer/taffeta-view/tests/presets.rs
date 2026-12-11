//! All desktop prescriptions must build and supply rays for display.

use taffeta_view::presets::Preset;

#[test]
fn all_builtin_designs_build_and_trace() -> Result<(), Box<dyn std::error::Error>> {
    let counts = [2, 3, 5, 2, 4, 42, 43, 29];
    for (preset, expected) in Preset::ALL.into_iter().zip(counts) {
        let prescription = preset.build()?;
        let scene = prescription.view()?;
        assert_eq!(scene.elements.len(), expected, "{}", preset.label());
        let rays = prescription
            .trace_rays()
            .map_err(|error| format!("{}: {error}", preset.label()))?;
        assert!(
            rays.groups
                .iter()
                .flat_map(|group| &group.paths)
                .any(|path| path.points.len() > 1),
            "{} has no traced rays",
            preset.label(),
        );
    }
    Ok(())
}

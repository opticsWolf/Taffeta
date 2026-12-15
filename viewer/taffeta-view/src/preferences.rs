//! Viewer preferences stored outside the project.

use std::io::{self, Write};
use std::path::PathBuf;

use serde::{Deserialize, Serialize, de::DeserializeOwned};

/// Persistent shell preferences.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Preferences {
    /// Use the light palette.
    pub light: bool,
    /// Fraction of the colour pane assigned to the upper split.
    pub colour_upper: f32,
    /// Share of the upper colour split assigned to the spectrum.
    pub colour_spectrum: f32,
    /// Share of the lower colour split assigned to detector images.
    pub colour_maps: f32,
    /// Height fraction of the auxiliary dock.
    pub dock: f32,
}

impl Default for Preferences {
    fn default() -> Self {
        Self {
            light: false,
            colour_upper: 0.48,
            colour_spectrum: 0.46,
            colour_maps: 0.37,
            dock: 0.62,
        }
    }
}

/// Typed JSON documents supported by the viewer.
pub trait ConfigDocument: Serialize + DeserializeOwned + Default {
    /// Filename in the per-user Taffeta viewer config directory.
    const FILE_NAME: &'static str;

    /// Load the document, defaulting when it has not been saved before.
    fn load() -> io::Result<Self> {
        let contents = match std::fs::read(config_path(Self::FILE_NAME)?) {
            Ok(contents) => contents,
            Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(Self::default()),
            Err(error) => return Err(error),
        };
        serde_json::from_slice(&contents).map_err(io::Error::other)
    }

    /// Save using an atomic replacement so a partial write keeps the previous document.
    fn save(&self) -> io::Result<()> {
        let path = config_path(Self::FILE_NAME)?;
        let directory = path
            .parent()
            .ok_or_else(|| io::Error::other("Missing config directory"))?;
        std::fs::create_dir_all(directory)?;
        let mut file = tempfile::NamedTempFile::new_in(directory)?;
        serde_json::to_writer_pretty(&mut file, self).map_err(io::Error::other)?;
        writeln!(file)?;
        file.persist(path)?;
        Ok(())
    }
}

impl ConfigDocument for Preferences {
    const FILE_NAME: &'static str = "preferences.json";
}

fn config_path(filename: &str) -> io::Result<PathBuf> {
    dirs::config_dir()
        .map(|dir| dir.join("taffeta-viewer").join(filename))
        .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, "User config directory unavailable"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preferences_round_trip() -> serde_json::Result<()> {
        let preferences = Preferences {
            light: true,
            colour_upper: 0.65,
            colour_spectrum: 0.4,
            colour_maps: 0.6,
            dock: 0.52,
        };
        assert_eq!(
            preferences,
            serde_json::from_slice(&serde_json::to_vec(&preferences)?)?
        );
        assert_eq!(Preferences::default(), serde_json::from_str("{}")?);
        Ok(())
    }
}

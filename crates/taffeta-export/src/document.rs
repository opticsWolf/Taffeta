//! A Format 1 document from a file, ready to export.

use std::path::{Path, PathBuf};

use serde::de::DeserializeOwned;
use serde_json::Value;
use taffeta::io::document::{
    AssemblyDocument, ComponentDocument, ComponentRef, Diagnostic, validate_assembly_with, validate_component,
};
use taffeta::{AssemblyBuild, Finding, assembly_system, component_rows};
use taffeta_core::MaterialLibrary;
use taffeta_seq::SequentialSystem;

use crate::error::{Error, Result};
use crate::model::Model;

/// A document as a traceable system.
#[derive(Debug, Clone)]
pub struct Document {
    /// Its name.
    pub name: String,
    /// What the build could not carry exactly, in words.
    pub findings: Vec<String>,
    built: Built,
}

#[derive(Debug, Clone)]
enum Built {
    Component(SequentialSystem),
    Assembly(Box<AssemblyBuild>),
}

impl Document {
    /// Reads a `taffeta.component/1` or `taffeta.assembly/1` file. The component
    /// files of an assembly are looked up from its folder.
    ///
    /// # Errors
    /// When a file cannot be read, is no such document, fails the checks of
    /// Format 1, or cannot be built with the glasses of `catalogue`.
    pub fn read(path: &Path, catalogue: &MaterialLibrary) -> Result<Self> {
        let text = read(path)?;
        let value: Value = parse(&text, path)?;
        match value.get("format").and_then(Value::as_str) {
            Some("taffeta.component/1") => {
                let document: ComponentDocument = parse(&text, path)?;
                check(path, &validate_component(&document))?;
                let build = component_rows(&document, catalogue)?;
                let system = build.builder().build(&build.catalogue(catalogue))?;
                Ok(Self {
                    name: document.name,
                    findings: build.findings.iter().map(in_words).collect(),
                    built: Built::Component(system),
                })
            }
            Some("taffeta.assembly/1") => {
                let document: AssemblyDocument = parse(&text, path)?;
                let folder = path.parent().unwrap_or(Path::new(""));
                let files = files(&document, folder)?;
                let load = |reference: &ComponentRef| match reference {
                    ComponentRef::Path { path } => {
                        let found = files.iter().find(|(name, _)| name == path);
                        found.map(|(_, component)| component.clone())
                    }
                    ComponentRef::Inline { inline } => Some((**inline).clone()),
                    ComponentRef::Ref { .. } => None,
                };
                check(path, &validate_assembly_with(&document, &load))?;
                let build = assembly_system(&document, &load, catalogue)?;
                Ok(Self {
                    name: document.name,
                    findings: build.findings.iter().map(in_words).collect(),
                    built: Built::Assembly(Box::new(build)),
                })
            }
            _ => Err(Error::Invalid(format!(
                "{}: `format` must be \"taffeta.component/1\" or \"taffeta.assembly/1\"",
                path.display()
            ))),
        }
    }

    /// The system.
    #[must_use]
    pub fn system(&self) -> &SequentialSystem {
        match &self.built {
            Built::Component(system) => system,
            Built::Assembly(build) => &build.system,
        }
    }

    /// The same document with an image plane this far after the last surface. A
    /// component has none of its own.
    ///
    /// # Errors
    /// When the distance is negative or not finite.
    pub fn with_image_plane(mut self, distance_mm: f64) -> Result<Self> {
        let system = self.system().clone().with_image_plane(distance_mm, None)?;
        match &mut self.built {
            Built::Component(old) => *old = system,
            Built::Assembly(build) => build.system = system,
        }
        Ok(self)
    }

    /// The model to export.
    ///
    /// # Errors
    /// As [`Model::from_system`].
    pub fn model(&self) -> Result<Model> {
        match &self.built {
            Built::Component(system) => Model::from_system(&self.name, system),
            Built::Assembly(build) => Model::from_assembly(&self.name, build),
        }
    }
}

fn in_words(finding: &Finding) -> String {
    format!("{}: {}", finding.path, finding.detail)
}

fn read(path: &Path) -> Result<String> {
    std::fs::read_to_string(path).map_err(|source| Error::Io {
        path: path.to_owned(),
        source,
    })
}

fn parse<T: DeserializeOwned>(text: &str, path: &Path) -> Result<T> {
    serde_json::from_str(text).map_err(|error| Error::Invalid(format!("{}: {error}", path.display())))
}

/// The component files that an assembly names, by the name it uses.
fn files(assembly: &AssemblyDocument, folder: &Path) -> Result<Vec<(String, ComponentDocument)>> {
    let mut files: Vec<(String, ComponentDocument)> = Vec::new();
    for instance in &assembly.instances {
        if let ComponentRef::Path { path } = &instance.component
            && files.iter().all(|(name, _)| name != path)
        {
            let file: PathBuf = folder.join(path);
            files.push((path.clone(), parse(&read(&file)?, &file)?));
        }
    }
    Ok(files)
}

fn check(path: &Path, diagnostics: &[Diagnostic]) -> Result<()> {
    let errors: Vec<String> = diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| format!("{} at {}: {}", d.code, d.path, d.message))
        .collect();
    if errors.is_empty() {
        Ok(())
    } else {
        Err(Error::Invalid(format!("{}: {}", path.display(), errors.join("; "))))
    }
}

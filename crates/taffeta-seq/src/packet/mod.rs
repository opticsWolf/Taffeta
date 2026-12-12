//! Four-lane sequential tracing with a scalar continuation for exceptional lanes.

mod geometry;
mod kernel;
mod lanes;
mod polarized;

pub use polarized::{
    PolarizedBundleRay, PolarizedFieldRay, trace_polarized_bundle, trace_polarized_field_bundle,
};

use taffeta_core::coating::Coating;
use taffeta_core::fresnel::Index;
use taffeta_core::geometry::RadialProfile;
use taffeta_core::interaction::SimpleInteraction;
use taffeta_core::{Aperture, Ray, Surface, Vec3};

use crate::Result;
use crate::system::ResolvedSystem;
use crate::trace::{Indices, SurfaceRecord, TraceBuffers, TraceSummary};

/// Controls the execution and optical-path reference for a bundle.
#[derive(Debug, Clone, Copy, Default)]
pub struct BundleOptions<'a> {
    /// Use the scalar tracer even when a packet program is available.
    pub force_scalar: bool,
    /// Chief geometric segment lengths by surface, in mm. When present,
    /// the optical path is accumulated relative to these lengths.
    pub reference: Option<&'a [f64]>,
}

/// The trace summary and image-surface record of one bundle ray.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BundleRay {
    /// Trace outcome through the last reached surface.
    pub summary: TraceSummary,
    /// The image-surface hit, if reached (including a vignetted image hit).
    pub image: Option<SurfaceRecord>,
}

#[derive(Debug)]
struct Operation<'a> {
    profile: RadialProfile<'a>,
    interaction: SimpleInteraction,
    coating: Option<&'a dyn Coating>,
    bare_fresnel: bool,
    surface: &'a Surface,
    aperture: Option<&'a Aperture>,
    n_next: Index,
    /// Pure translations have no per-lane quaternion work.
    translation: Option<(Vec3, Vec3)>,
}

/// A resolved system prepared for packet tracing at one wavelength.
///
/// The program borrows the prescription and can be reused across bundles.
#[derive(Debug)]
pub struct PacketProgram<'a> {
    system: &'a ResolvedSystem,
    wavelength_nm: f64,
    indices: Indices,
    ops: Vec<Operation<'a>>,
}

impl<'a> PacketProgram<'a> {
    /// Compiles a system whose complete geometry and interactions are supported
    /// and whose materials give finite real indices at `wavelength_nm`.
    #[must_use]
    pub fn compile(system: &'a ResolvedSystem, wavelength_nm: f64) -> Option<Self> {
        let indices = Indices::new(system, wavelength_nm);
        Self::compile_with(system, wavelength_nm, &indices)
    }

    pub(crate) fn compile_with(
        system: &'a ResolvedSystem,
        wavelength_nm: f64,
        indices: &Indices,
    ) -> Option<Self> {
        if !(wavelength_nm.is_finite() && wavelength_nm > 0.0 && is_real(indices.object())) {
            return None;
        }
        let ops = system
            .surfaces()
            .iter()
            .enumerate()
            .map(|(i, row)| {
                let surface = &row.surface;
                let profile = surface.geometry.radial_profile()?;
                let (interaction, coating) = surface.interaction.simple_interaction()?;
                let n_next = indices.after(i).filter(|&n| is_real(n))?;
                for (x, y) in [
                    (0.0, 0.0),
                    (0.001, -0.002),
                    (0.1, 0.2),
                    (-0.5, 0.25),
                    (2.0, 3.0),
                ] {
                    let expected = surface.geometry.sag(x, y).map(f64::to_bits);
                    if expected != profile.sag(x, y).map(f64::to_bits) {
                        return None;
                    }
                }
                let frame = &surface.frame;
                let translation = frame
                    .rotation_matrix()
                    .is_identity(0.0)
                    .then(|| (frame.to_local_point(Vec3::zeros()), frame.origin()));
                let coating = coating.or(surface.coating.as_deref());
                Some(Operation {
                    profile,
                    interaction,
                    coating,
                    bare_fresnel: coating.is_none_or(Coating::is_bare_fresnel),
                    surface,
                    aperture: surface.aperture.as_ref(),
                    n_next,
                    translation,
                })
            })
            .collect::<Option<Vec<_>>>()?;
        Some(Self {
            system,
            wavelength_nm,
            indices: indices.clone(),
            ops,
        })
    }

    /// Replaces `out` with the trace for each input ray in order.
    ///
    /// Rays at a different wavelength trace with their own indices. A
    /// reference, if supplied, applies to all rays.
    ///
    /// # Errors
    /// Propagates the same trace errors as the single-ray tracer.
    pub fn trace(
        &self,
        rays: &[Ray],
        options: BundleOptions<'_>,
        out: &mut Vec<BundleRay>,
    ) -> Result<()> {
        out.clear();
        out.reserve(rays.len());
        if rays
            .iter()
            .any(|ray| ray.wavelength_nm != self.wavelength_nm)
        {
            return trace_bundle(self.system, rays, options, out);
        }
        if options.force_scalar {
            return trace_scalar(self.system, rays, &self.indices, options.reference, out);
        }
        let mut buffers = TraceBuffers::default();
        for chunk in rays.chunks(4) {
            self.trace_packet(chunk, options.reference, &mut buffers, out)?;
        }
        Ok(())
    }
}

fn is_real(index: Index) -> bool {
    index.re.is_finite() && index.im == 0.0
}

/// Replaces `out` with one trace per input ray. Consecutive runs at the same
/// wavelength share their indices and, when supported, a packet program.
///
/// # Errors
/// Propagates the same trace errors as the single-ray tracer.
pub fn trace_bundle(
    system: &ResolvedSystem,
    mut rays: &[Ray],
    options: BundleOptions<'_>,
    out: &mut Vec<BundleRay>,
) -> Result<()> {
    out.clear();
    out.reserve(rays.len());
    while let Some(first) = rays.first() {
        let wavelength = first.wavelength_nm;
        let count = 1 + rays[1..]
            .iter()
            .take_while(|r| r.wavelength_nm == wavelength)
            .count();
        let (group, rest) = rays.split_at(count);
        let indices = Indices::new(system, wavelength);
        let program = (!options.force_scalar && group.len() > 1)
            .then(|| PacketProgram::compile_with(system, wavelength, &indices))
            .flatten();
        if let Some(program) = program {
            let mut buffers = TraceBuffers::default();
            for chunk in group.chunks(4) {
                program.trace_packet(chunk, options.reference, &mut buffers, out)?;
            }
        } else {
            trace_scalar(system, group, &indices, options.reference, out)?;
        }
        rays = rest;
    }
    Ok(())
}

fn trace_scalar(
    system: &ResolvedSystem,
    rays: &[Ray],
    indices: &Indices,
    reference: Option<&[f64]>,
    out: &mut Vec<BundleRay>,
) -> Result<()> {
    let mut buffers = TraceBuffers::with_capacity(1);
    for ray in rays {
        out.push(scalar_ray(system, ray, indices, reference, &mut buffers)?);
    }
    Ok(())
}

fn scalar_ray(
    system: &ResolvedSystem,
    ray: &Ray,
    indices: &Indices,
    reference: Option<&[f64]>,
    buffers: &mut TraceBuffers,
) -> Result<BundleRay> {
    let summary = match reference {
        Some(reference) => buffers.trace_to_image_relative(system, ray, indices, reference)?,
        None => buffers.trace_to_image(system, ray, indices)?,
    };
    Ok(BundleRay {
        summary,
        image: buffers.records().first().copied(),
    })
}

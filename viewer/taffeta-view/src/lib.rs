//! UI-free tools for displaying Taffeta optical systems.

mod camera;
pub mod colour;
mod mesh;
mod pick;
pub mod presets;
mod rays;
mod scene;
mod zmx;

pub use camera::Camera;
pub use mesh::{Mesh, Vertex, lens_solid, tessellate};
pub use pick::{Pick, SectionPlane};
pub use rays::{RayColor, RayGroup, RayPath, RaySegment, RaySet};
pub use scene::{Element, Grating, Role, ViewScene, ViewSurface};
pub use taffeta_core::Ray;
pub use taffeta_core::{Vec2, Vec3};
pub use zmx::{import_zmx, load_zmx};

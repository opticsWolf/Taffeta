use std::ops::Range;

use bytemuck::{Pod, Zeroable};
use taffeta_view::{Camera, Vec3, ViewScene};
use wgpu::util::DeviceExt;

use crate::viewport::{DEPTH_FORMAT, FORMAT, SAMPLES};

#[derive(Clone, Copy, Pod, Zeroable)]
#[repr(C)]
struct Vertex {
    position: [f32; 3],
    normal: [f32; 3],
    color: [f32; 4],
}

struct Draw {
    vertices: Range<u32>,
    center: Vec3,
    transparent: bool,
}

pub(crate) struct Optics {
    opaque: wgpu::RenderPipeline,
    transparent_back: wgpu::RenderPipeline,
    transparent_front: wgpu::RenderPipeline,
    vertices: Option<wgpu::Buffer>,
    draws: Vec<Draw>,
}

impl Optics {
    pub(crate) fn new(device: &wgpu::Device, layout: &wgpu::PipelineLayout) -> Self {
        let shader = device.create_shader_module(wgpu::include_wgsl!("optics.wgsl"));
        let pipeline = |transparent: bool, cull: Option<wgpu::Face>, label| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some("vs_main"),
                    compilation_options: Default::default(),
                    buffers: &[wgpu::VertexBufferLayout {
                        array_stride: std::mem::size_of::<Vertex>() as u64,
                        step_mode: wgpu::VertexStepMode::Vertex,
                        attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3, 2 => Float32x4],
                    }],
                },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some("fs_main"),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState {
                        format: FORMAT,
                        blend: transparent.then_some(wgpu::BlendState::ALPHA_BLENDING),
                        write_mask: wgpu::ColorWrites::ALL,
                    })],
                }),
                primitive: wgpu::PrimitiveState { cull_mode: cull, ..Default::default() },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: DEPTH_FORMAT,
                    depth_write_enabled: !transparent,
                    depth_compare: wgpu::CompareFunction::LessEqual,
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: wgpu::MultisampleState { count: SAMPLES, ..Default::default() },
                multiview: None,
                cache: None,
            })
        };
        Self {
            opaque: pipeline(false, None, "Opaque optics"),
            transparent_back: pipeline(true, Some(wgpu::Face::Front), "Back of translucent optics"),
            transparent_front: pipeline(
                true,
                Some(wgpu::Face::Back),
                "Front of translucent optics",
            ),
            vertices: None,
            draws: Vec::new(),
        }
    }

    pub(crate) fn set_scene(&mut self, device: &wgpu::Device, scene: &ViewScene) {
        let mut vertices = Vec::new();
        self.draws.clear();
        for element in &scene.elements {
            let mesh = &element.mesh;
            let start = vertices.len() as u32;
            let center = mesh.vertices.iter().map(|v| v.position).sum::<Vec3>()
                / (mesh.vertices.len() as f64).max(1.0);
            for (i, face) in mesh.triangles.iter().enumerate() {
                let [a, b, c] = face.map(|id| mesh.vertices[id as usize]);
                let normal = mesh.wall_start.filter(|&wall| i >= wall).and_then(|_| {
                    (b.position - a.position)
                        .cross(&(c.position - a.position))
                        .try_normalize(1e-14)
                });
                vertices.extend([a, b, c].map(|v| Vertex {
                    position: v.position.cast::<f32>().into(),
                    normal: normal.unwrap_or(v.normal).cast::<f32>().into(),
                    color: element.color,
                }));
            }
            self.draws.push(Draw {
                vertices: start..vertices.len() as u32,
                center,
                transparent: element.color[3] < 1.0,
            });
        }
        self.vertices = (!vertices.is_empty()).then(|| {
            device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("Optical element triangles"),
                contents: bytemuck::cast_slice(&vertices),
                usage: wgpu::BufferUsages::VERTEX,
            })
        });
    }

    pub(crate) fn draw(&self, pass: &mut wgpu::RenderPass<'_>, camera: &Camera) {
        let Some(vertices) = &self.vertices else {
            return;
        };
        pass.set_vertex_buffer(0, vertices.slice(..));
        pass.set_pipeline(&self.opaque);
        let mut transparent = Vec::new();
        let forward = (camera.target - camera.eye()).normalize();
        for (index, draw) in self.draws.iter().enumerate() {
            if draw.transparent {
                transparent.push((index, forward.dot(&draw.center)));
            } else {
                pass.draw(draw.vertices.clone(), index as u32..index as u32 + 1);
            }
        }
        transparent.sort_by(|(_, a), (_, b)| b.total_cmp(a));
        for (index, _) in transparent {
            let draw = &self.draws[index];
            let instance = index as u32..index as u32 + 1;
            pass.set_pipeline(&self.transparent_back);
            pass.draw(draw.vertices.clone(), instance.clone());
            pass.set_pipeline(&self.transparent_front);
            pass.draw(draw.vertices.clone(), instance);
        }
    }
}

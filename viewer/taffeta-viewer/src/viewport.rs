use bytemuck::{Pod, Zeroable};
use taffeta_view::{Camera, RaySegment, SectionPlane, ViewScene};
use wgpu::util::DeviceExt;

use crate::optics::Optics;

pub(crate) const FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Bgra8UnormSrgb;
pub(crate) const DEPTH_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Depth24Plus;
pub(crate) const SAMPLES: u32 = 4;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct RenderOptions {
    pub(crate) selected: Option<usize>,
    pub(crate) section: Option<SectionPlane>,
    pub(crate) background: [f32; 3],
    pub(crate) grid: [f32; 3],
}

pub(crate) trait Viewport {
    fn set_scene(&mut self, scene: &ViewScene);
    fn set_rays(&mut self, rays: &[RaySegment]);

    /// Render tightly packed BGRA pixels for the given camera and size.
    fn render(
        &mut self,
        camera: &Camera,
        size: [u32; 2],
        options: RenderOptions,
    ) -> Result<Vec<u8>, Box<dyn std::error::Error>>;
}

#[derive(Clone, Copy, Pod, Zeroable)]
#[repr(C)]
struct Vertex {
    position: [f32; 3],
    color: [f32; 3],
}

#[derive(Clone, Copy, Pod, Zeroable)]
#[repr(C)]
struct Uniform {
    view_projection: [[f32; 4]; 4],
    eye: [f32; 4],
    section: [f32; 4],
    options: [u32; 4],
    grid: [f32; 4],
}

pub(crate) struct Offscreen {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::RenderPipeline,
    ray_pipeline: wgpu::RenderPipeline,
    rays: Option<(wgpu::Buffer, u32)>,
    optics: Optics,
    grid: wgpu::Buffer,
    count: u32,
    uniform: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    targets: Vec<Target>,
}

struct Target {
    size: [u32; 2],
    texture: wgpu::Texture,
    color: wgpu::TextureView,
    depth: wgpu::TextureView,
    readback: wgpu::Buffer,
    stride: u32,
}

impl Offscreen {
    pub(crate) async fn new() -> Result<Self, Box<dyn std::error::Error>> {
        let instance = wgpu::Instance::default();
        let adapter = instance
            .request_adapter(&wgpu::RequestAdapterOptions::default())
            .await?;
        let (device, queue) = adapter
            .request_device(&wgpu::DeviceDescriptor::default())
            .await?;
        let bindings = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("Viewport uniforms"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            }],
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("Viewport pipeline layout"),
            bind_group_layouts: &[&bindings],
            push_constant_ranges: &[],
        });
        let optics = Optics::new(&device, &layout);
        let shader = device.create_shader_module(wgpu::include_wgsl!("viewport.wgsl"));
        let line_pipeline = |label, vertex, fragment| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(&layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some(vertex),
                    compilation_options: Default::default(),
                    buffers: &[wgpu::VertexBufferLayout {
                        array_stride: std::mem::size_of::<Vertex>() as u64,
                        step_mode: wgpu::VertexStepMode::Vertex,
                        attributes: &wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3],
                    }],
                },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(fragment),
                    compilation_options: Default::default(),
                    targets: &[Some(FORMAT.into())],
                }),
                primitive: wgpu::PrimitiveState {
                    topology: wgpu::PrimitiveTopology::LineList,
                    ..Default::default()
                },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: DEPTH_FORMAT,
                    depth_write_enabled: false,
                    depth_compare: wgpu::CompareFunction::LessEqual,
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: wgpu::MultisampleState {
                    count: SAMPLES,
                    ..Default::default()
                },
                multiview: None,
                cache: None,
            })
        };
        let pipeline = line_pipeline("Viewport grid", "vs_main", "fs_main");
        let ray_pipeline = line_pipeline("Traced rays", "vs_main", "fs_ray");
        let uniform = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("View projection"),
            size: std::mem::size_of::<Uniform>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &bindings,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: uniform.as_entire_binding(),
            }],
        });
        let vertices = grid_vertices();
        let grid = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("Grid and axes"),
            contents: bytemuck::cast_slice(&vertices),
            usage: wgpu::BufferUsages::VERTEX,
        });
        Ok(Self {
            device,
            queue,
            pipeline,
            ray_pipeline,
            rays: None,
            optics,
            grid,
            count: vertices.len() as u32,
            uniform,
            bind_group,
            targets: Vec::new(),
        })
    }
}

fn grid_vertices() -> Vec<Vertex> {
    let mut vertices = Vec::new();
    let mut line = |a, b, color| {
        vertices.extend([Vertex { position: a, color }, Vertex { position: b, color }]);
    };
    for step in -10..=10 {
        let step = step as f32;
        let gray = [0.0; 3];
        line([step, 0.0, -10.0], [step, 0.0, 10.0], gray);
        line([-10.0, 0.0, step], [10.0, 0.0, step], gray);
    }
    for (end, color) in [
        ([10.0, 0.0, 0.0], [0.85, 0.19, 0.15]),
        ([0.0, 10.0, 0.0], [0.23, 0.74, 0.32]),
        ([0.0, 0.0, 10.0], [0.16, 0.48, 0.93]),
    ] {
        line([0.0; 3], end, color);
    }
    vertices
}

impl Target {
    fn new(device: &wgpu::Device, size: [u32; 2]) -> Self {
        let [width, height] = size;
        let attachment = |label, format, sample_count, usage| {
            device.create_texture(&wgpu::TextureDescriptor {
                label: Some(label),
                size: wgpu::Extent3d {
                    width,
                    height,
                    depth_or_array_layers: 1,
                },
                mip_level_count: 1,
                sample_count,
                dimension: wgpu::TextureDimension::D2,
                format,
                usage,
                view_formats: &[],
            })
        };
        let render = wgpu::TextureUsages::RENDER_ATTACHMENT;
        let texture = attachment(
            "Viewport resolved color",
            FORMAT,
            1,
            render | wgpu::TextureUsages::COPY_SRC,
        );
        let color = attachment("Viewport multisampled color", FORMAT, SAMPLES, render)
            .create_view(&Default::default());
        let depth = attachment("Viewport depth", DEPTH_FORMAT, SAMPLES, render)
            .create_view(&Default::default());
        let stride = (width * 4).next_multiple_of(wgpu::COPY_BYTES_PER_ROW_ALIGNMENT);
        let readback = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("Viewport readback"),
            size: u64::from(stride) * u64::from(height),
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });
        Self {
            size,
            texture,
            color,
            depth,
            readback,
            stride,
        }
    }
}

impl Viewport for Offscreen {
    fn set_scene(&mut self, scene: &ViewScene) {
        self.optics.set_scene(&self.device, scene);
    }

    fn set_rays(&mut self, rays: &[RaySegment]) {
        let vertices: Vec<_> = rays
            .iter()
            .flat_map(|ray| {
                ray.points.map(|point| Vertex {
                    position: point.cast::<f32>().into(),
                    color: ray.color,
                })
            })
            .collect();
        self.rays = (!vertices.is_empty()).then(|| {
            let buffer = self
                .device
                .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: Some("Traced ray segments"),
                    contents: bytemuck::cast_slice(&vertices),
                    usage: wgpu::BufferUsages::VERTEX,
                });
            (buffer, vertices.len() as u32)
        });
    }

    fn render(
        &mut self,
        camera: &Camera,
        size: [u32; 2],
        options: RenderOptions,
    ) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
        if size
            .into_iter()
            .any(|side| side == 0 || side > self.device.limits().max_texture_dimension_2d)
        {
            return Err("viewport dimensions exceed the GPU texture limit".into());
        }
        let target = self
            .targets
            .iter()
            .position(|target| target.size == size)
            .map_or_else(
                || Target::new(&self.device, size),
                |index| self.targets.remove(index),
            );
        let [width, height] = size;
        let aspect = f64::from(width) / f64::from(height);
        let matrix = (camera.projection(aspect) * camera.view()).cast::<f32>();
        let section = options.section.map_or([0.0; 4], |plane| {
            plane
                .normal
                .push(-plane.normal.dot(&plane.origin))
                .cast::<f32>()
                .into()
        });
        let uniform = Uniform {
            grid: [options.grid[0], options.grid[1], options.grid[2], 1.0],
            view_projection: matrix.into(),
            eye: camera.eye().push(1.0).cast::<f32>().into(),
            section,
            options: [
                options.selected.map_or(u32::MAX, |index| index as u32),
                u32::from(options.section.is_some()),
                0,
                0,
            ],
        };
        self.queue
            .write_buffer(&self.uniform, 0, bytemuck::bytes_of(&uniform));
        let view = target.texture.create_view(&Default::default());
        let mut encoder = self.device.create_command_encoder(&Default::default());
        {
            let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("Viewport"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &target.color,
                    resolve_target: Some(&view),
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(wgpu::Color {
                            r: f64::from(options.background[0]),
                            g: f64::from(options.background[1]),
                            b: f64::from(options.background[2]),
                            a: 1.0,
                        }),
                        store: wgpu::StoreOp::Discard,
                    },
                })],
                depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                    view: &target.depth,
                    depth_ops: Some(wgpu::Operations {
                        load: wgpu::LoadOp::Clear(1.0),
                        store: wgpu::StoreOp::Discard,
                    }),
                    stencil_ops: None,
                }),
                ..Default::default()
            });
            pass.set_bind_group(0, &self.bind_group, &[]);
            if camera.kind == taffeta_view::CameraView::Perspective {
                pass.set_pipeline(&self.pipeline);
                pass.set_vertex_buffer(0, self.grid.slice(..));
                pass.draw(0..self.count, 0..1);
            }
            self.optics.draw(&mut pass, camera);
            if let Some((rays, count)) = &self.rays {
                pass.set_pipeline(&self.ray_pipeline);
                pass.set_vertex_buffer(0, rays.slice(..));
                pass.draw(0..*count, 0..1);
            }
        }
        encoder.copy_texture_to_buffer(
            target.texture.as_image_copy(),
            wgpu::TexelCopyBufferInfo {
                buffer: &target.readback,
                layout: wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(target.stride),
                    rows_per_image: Some(height),
                },
            },
            target.texture.size(),
        );
        let submitted = self.queue.submit([encoder.finish()]);
        let (send, receive) = std::sync::mpsc::channel();
        let slice = target.readback.slice(..);
        slice.map_async(wgpu::MapMode::Read, move |result| {
            let _ = send.send(result);
        });
        self.device
            .poll(wgpu::PollType::WaitForSubmissionIndex(submitted))?;
        receive.recv()??;
        let mapped = slice.get_mapped_range();
        let mut pixels = Vec::with_capacity(width as usize * height as usize * 4);
        for row in mapped.chunks_exact(target.stride as usize) {
            pixels.extend_from_slice(&row[..width as usize * 4]);
        }
        drop(mapped);
        target.readback.unmap();
        if self.targets.len() == 5 {
            self.targets.remove(0);
        }
        self.targets.push(target);
        Ok(pixels)
    }
}

"""Run with Blender 4.3 in a fresh background process. See README.md."""
import json
import math
from pathlib import Path
import sys

import bpy
from mathutils import Vector

args = sys.argv[sys.argv.index('--')+1:]
out = Path(args[0]).resolve()
out.mkdir(parents=True, exist_ok=True)
if bpy.data.filepath or not bpy.app.background:
    raise RuntimeError('Use blender -b --factory-startup, without an input scene')
bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
scene.unit_settings.system = 'METRIC'
S = json.loads(Path(__file__).with_name('scene.json').read_text(encoding='utf-8'))
r, f, s, o, d = (S[key] for key in ('rotor','fiber','sources','optics','display_only'))


def material(name, rgb, metallic=0.0, rough=.35):
    mat = bpy.data.materials.new(name)
    mat.diffuse_color = (*rgb, 1)
    mat.use_nodes = True
    p = mat.node_tree.nodes.get('Principled BSDF')
    p.inputs['Base Color'].default_value = (*rgb, 1)
    p.inputs['Metallic'].default_value = metallic
    p.inputs['Roughness'].default_value = rough
    return mat


palette = {
    'frame': material('Petrol enamel', (.017, .09, .115), .36),
    'deck': material('Slate', (.18, .225, .26), .55),
    'brass': material('Machined brass', (.63, .365, .11), .72, .28),
    'copper': material('Test mass', (.86, .27, .082), .74, .24),
    'heavy': material('Graphite', (.040, .060, .081), .56, .21),
    'light': material('Pearl', (.75, .805, .81), .30, .26),
    'steel': material('Satin steel', (.46, .55, .61), .80, .28),
    'mirror': material('Mirror', (.63, .86, .95), .86, .12),
    'beam': material('Ray guide', (.01, .85, .67)),
    'split': material('Sensor', (.01, .22, .24), .45, .32),
}
p = palette['beam'].node_tree.nodes.get('Principled BSDF')
p.inputs['Emission Color'].default_value = (.005, .90, .55, 1)
p.inputs['Emission Strength'].default_value = 2.5


def group(name):
    obj = bpy.data.objects.new(name, None)
    scene.collection.objects.link(obj)
    obj.empty_display_size = .003
    return obj


fixed, rotor, sight, guides = [group(x) for x in ('Fixed','Rotor','Optics','RayGuides')]
rotor['Izz_kg_m2'] = S['constants']['Izz']
rotor['kappa_Nm_per_rad'] = S['constants']['kappa']


def finish(name, parent, mat, bevel=0, smooth=False):
    obj = bpy.context.object
    obj.name = name
    obj.parent = parent
    obj.data.materials.append(palette[mat])
    if smooth:
        for face in obj.data.polygons:
            face.use_smooth = len(face.vertices) < 5
    if bevel:
        mod = obj.modifiers.new('Edge', 'BEVEL')
        mod.width = bevel
        mod.segments = 3
        mod.harden_normals = True
    return obj


def box(name, pos, size, mat, parent=None, bevel=.0, angle=0.):
    bpy.ops.mesh.primitive_cube_add(size=1, location=pos)
    bpy.context.object.dimensions = size
    bpy.ops.object.transform_apply(location=False, rotation=False, scale=True)
    bpy.context.object.rotation_euler.z = angle
    return finish(name, parent or fixed, mat, bevel)


def rod(name, a, b, radius, mat, parent):
    a, b = Vector(a), Vector(b)
    bpy.ops.mesh.primitive_cylinder_add(vertices=48, radius=radius, depth=(b-a).length,
                                       location=(a+b)/2)
    bpy.context.object.rotation_euler = (b-a).to_track_quat('Z','Y').to_euler()
    return finish(name, parent, mat, smooth=True)


def ball(name, pos, radius, mat, parent):
    bpy.ops.mesh.primitive_uv_sphere_add(segments=64, ring_count=32, radius=radius, location=pos)
    return finish(name, parent, mat, smooth=True)


for name, pos, size, mat in d['boxes']:
    box(name, pos, size, mat, bevel=0 if name.startswith('Deck') else min(size)*.08)
x, y = d['leg_xy_abs']
z1, z2 = d['leg_bottom_z'], d['leg_top_z']
for i, (a,b) in enumerate([(x,y),(-x,y),(-x,-y),(x,-y)]):
    box('Leg'+str(i), (a,b,(z1+z2)/2), [d['leg_width']]*2+[z2-z1], 'frame', bevel=.002)
rod('Fiber', f['bottom'], f['top'], f['diameter']/2, 'heavy', fixed)
for name in ('plus','minus'):
    a,b,h = s[name]
    ball('Source_'+name, (a,b,h), s['radius'], 'copper', fixed)
    rod('Stem_'+name, (a,b,h+s['radius']), (a,b,d['weight_stem_top_z']),
        d['weight_stem_radius'], 'brass', fixed)
rod('Hub', (0,0,-r['hub_height']), (0,0,0), r['hub_radius'], 'brass', rotor)
for k, m in enumerate(r['tip_kg']):
    a = 2*math.pi*k/r['tip_count']
    axis = Vector((math.sin(a),math.cos(a),0))
    center = axis*r['orbit_radius']
    rod('Spoke_'+str(k), axis*r['hub_radius']*.90, center, r['spoke_radius'], 'steel', rotor)
    tip = ball('Tip_'+str(k), center, r['tip_radius'], 'heavy' if k%2==0 else 'light', rotor)
    tip['mass_kg'] = m
ball('BallastShell', r['ballast_center'], r['ballast_outer_radius'], 'deck', rotor)
rod('Spindle', (0,0,-r['hub_height']), (0,0,r['ballast_center'][2]+r['ballast_outer_radius']),
    r['spindle_radius'], 'steel', rotor)
box('Post', (0,0,r['post_size'][2]/2), r['post_size'], 'steel', rotor)
a,b,h = r['first_vane_center']
for i in range(r['vane_count']):
    box('Vane_'+str(i), (a,b,h), r['vane_size'], 'mirror', rotor, angle=-i*math.pi/2)
    a,b = b,-a

E, H, B, D = (Vector(o[key]) for key in ('laser_exit','mirror_hit_neutral',
                                         'splitter_center','detector_face_center'))
rod('Laser', E, E+Vector((d['laser_length'],0,0)), d['laser_radius'], 'heavy', sight)
box('Splitter', B, d['splitter_size'], 'mirror', sight, angle=math.pi/4)
width, depth, height = d['detector_size']
for i, sign in enumerate((-1,1)):
    box('Diode_'+str(i), D+Vector((sign*width/4,-depth/2,0)),
        (width*.49,depth,height), 'split', sight)
rod('AxialPath', E, H, .00014, 'beam', guides)
rod('ReturnPath', B, D, .00014, 'beam', guides)
scene.world = bpy.data.worlds.new('Daylight')
scene.world.use_nodes = True
scene.world.node_tree.nodes['Background'].inputs[0].default_value = (.96,.975,.99,1)
scene.render.engine = 'CYCLES'
scene.cycles.samples = 48
scene.cycles.use_denoising = False
scene.render.resolution_percentage = 100
scene.render.resolution_x, scene.render.resolution_y = 1280, 920
scene.view_settings.view_transform = 'AgX'
for pos, energy, size in [((-.35,-.45,.55),10,.45),((.4,.45,.6),14,.34),((.42,-.28,.12),3,.28)]:
    bpy.ops.object.light_add(type='AREA', location=pos)
    light = bpy.context.object
    light.data.energy = energy
    light.data.size = size
    light.rotation_euler = (-Vector(pos)).to_track_quat('-Z','Y').to_euler()


def camera(name, pos, target, span):
    bpy.ops.object.camera_add(location=pos)
    cam = bpy.context.object
    cam.name = name
    cam.data.type = 'ORTHO'
    cam.data.ortho_scale = span
    cam.data.clip_start = .0001
    cam.data.clip_end = 10
    cam.rotation_euler = (Vector(target)-Vector(pos)).to_track_quat('-Z','Y').to_euler()
    return cam


camera('WholeStand', (.55,-1.6,.12), (0,0,-.35), 1.80)
camera('Plan', (0,0,.16), (0,0,0), .33)
camera('Sight', (.12,-.09,.092), (.026,0,.026), .115)
scene.camera = camera('Bench', (-.27,-.70,.54), (0,0,.039), .501)
for area in bpy.context.screen.areas:
    if area.type == 'VIEW_3D':
        area.spaces.active.region_3d.view_perspective = 'CAMERA'
        area.spaces.active.overlay.show_overlays = False
        area.spaces.active.shading.color_type = 'MATERIAL'
# Use only relative output paths in the shared scene and preview.
scene.render.filepath = '//renders/'
scene.render.use_stamp_filename = False
for screen in bpy.data.screens:
    for area in screen.areas:
        for space in area.spaces:
            if space.type == 'FILE_BROWSER' and space.params:
                space.params.directory = b'//'
bpy.ops.object.select_all(action='DESELECT')
bpy.ops.wm.save_as_mainfile(filepath=str(out/'balance.blend'))
bpy.ops.export_scene.gltf(filepath=str(out/'balance.glb'), export_format='GLB',
                          export_yup=True, export_extras=True, export_apply=True,
                          export_animations=False, export_cameras=False, export_lights=False)
if '--render' in args:
    scene.render.filepath = str(out/'bench.png')
    bpy.ops.render.render(write_still=True)

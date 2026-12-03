# Navmesh
odin library for generating navigation meshes and performing pathfinding on them

## Usage
first make a navmesh

```odin

import nav "navmesh"
..

area := [][2]f32 {
  // some points
}
obstacles := [][][2]f32 {
  obstacle_a, obstacle_b
}

padding: f32 = 10
mesh :nav.Mesh = nav.mesh_make_from_area_obstacles(area, obstacles, padding, context.allocator)
```

Then you can perform pathfinding on the mesh

```odin

start := [2]f32 { 0, 1 }
end   := [2]f32 { 2, 3 }

path: [][2]f32 = nav.mesh_smooth_path_nearest(&mesh, start, end, context.allocator)
```
## Notes/Limitations
- currently obstacles that are defined to create rings will not work properly, i.e you cannot have islands of navigation surface, only one island

# Running the example
Navigate a command prompt to the directory and `odin run example`.
A window should open where you can navigate an agent around an obstacle course.

<img width="591" height="594" alt="image" src="https://github.com/user-attachments/assets/dd82d27e-9146-410a-a2e5-89a4c4d09fdb" />



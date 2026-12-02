package navmesh

import "core:mem"
import "core:math/linalg"
import "core:slice"
import pq "core:container/priority_queue"
import pm "poly_merge"

Mesh :: struct {
    points: [][2]f32,
    triangles: [][3]int,
    convexes: [][]int,
    convex_to_triangles: [][]int,
    triangle_to_convex: []int,

    convex_centres: [][2]f32,
    neighbors: [][dynamic]int,

    // cached
    vertex_triangles: []Triangle,
    vertex_convexes: []Polygon,

    exterior_convexes: []int,
    allocator: mem.Allocator,
}

mesh_make_from_area_obstacles :: proc(area: Polygon, obstacles: []Polygon, padding: f32, allocator := context.allocator) -> Mesh {

    obstacles := slice.clone(obstacles, context.temp_allocator)
    for &obstacle in obstacles {
        obstacle = shrink_merge(obstacle, -padding, context.temp_allocator)
    }
    merged := pm.merge_polys_multiple(obstacles, context.temp_allocator)

    all_polys := make([]Polygon, len(merged) + 1, context.temp_allocator)
    all_polys[0] = area
    for i in 1..<len(all_polys){
        all_polys[i] = merged[i - 1]
    }
    return mesh_make(all_polys, 8, allocator)
}

/*
Make a navmesh
Polygons define a series of regions in the navmesh.
CCW winding order donates a walkable reigon
CW winding order donates an obstacle
*/
mesh_make :: proc(polygons: []Polygon, convex_max_edges: int, allocator := context.allocator) -> (mesh: Mesh) {
    mesh.allocator = allocator

    constraints: [][2]int
    mesh.points, constraints = combine_polygons(polygons, mesh.allocator)

    mesh.triangles = constrained_delauney(mesh.points, constraints, mesh.allocator)

    mesh.convexes, mesh.convex_to_triangles = triangles_to_convex_polys(mesh.triangles, mesh.points, convex_max_edges, mesh.allocator)

    mesh.triangle_to_convex = make([]int, len(mesh.triangles), mesh.allocator)
    for convex, i in mesh.convexes {
        triangles := mesh.convex_to_triangles[i]
        for t in triangles {
            mesh.triangle_to_convex[t] = i
        }
    }

    // cache vertices
    {
        mesh.vertex_triangles = make([]Triangle, len(mesh.triangles), mesh.allocator)
        for triangle, i in mesh.triangles {
            mesh.vertex_triangles[i] = index_to_vertex(triangle, mesh.points)
        }

        mesh.vertex_convexes = make([]Polygon, len(mesh.convexes), mesh.allocator)
        for convex, i in mesh.convexes {
            mesh.vertex_convexes[i] = index_to_vertex_dynamic(convex, mesh.points, mesh.allocator)
        }
    }

    // centre points
    mesh.convex_centres = make([][2]f32, len(mesh.vertex_convexes), mesh.allocator)
    for &centre, i in mesh.convex_centres {
        centre = points_centre(mesh.vertex_convexes[i])
    }

    // neigbors
    mesh.neighbors = make([][dynamic]int, len(mesh.convexes), mesh.allocator)
    for &neighbors in mesh.neighbors {
        neighbors = make([dynamic]int, 0, 8, mesh.allocator)
    }

    for convex_a, a in mesh.convexes {

        for i in 0..<len(convex_a){
            edge_a := [2]int { convex_a[i], convex_a[(i + 1) % len(convex_a)] }

            for convex_b, b in mesh.convexes {
                if a == b do continue

                for j in 0..<len(convex_b){
                    edge_b := [2]int { convex_b[j], convex_b[(j + 1) % len(convex_b)] }
                    if edge_a == edge_b || edge_a.yx == edge_b do append(&mesh.neighbors[a], b)
                }
            }
        }
    }

    return mesh
}

get_edge_between :: proc(mesh: ^Mesh, convex_a_index, convex_b_index: int) -> [2][2]f32 {

    convex_a := mesh.convexes[convex_a_index]
    convex_b := mesh.convexes[convex_b_index]

    for i in 0..<len(convex_a){
        edge_a := [2]int { convex_a[i], convex_a[(i + 1) % len(convex_a)] }
        for j in 0..<len(convex_b){
            edge_b := [2]int { convex_b[j], convex_b[(j + 1) % len(convex_b)] }
            if edge_a == edge_b || edge_a.yx == edge_b {
                return { mesh.points[edge_b.x], mesh.points[edge_b.y] }
            }
        }
    }
    return {}
}

mesh_nearest_point :: proc(mesh: ^Mesh, from: [2]f32, exclude := []int{}) -> [2]f32 {
    if _, overlaps := mesh_overlap_point(mesh, from, exclude); !overlaps {
        _, _, nearest := get_nearest_edge_polys(mesh.vertex_convexes, from, exclude)
        EPSILON :: .0001
        nearest += linalg.normalize0(nearest - from) * EPSILON
        return nearest
    }
    return from
}

mesh_smooth_path_nearest :: proc(mesh: ^Mesh, start, end: [2]f32, allocator := context.allocator, exclude := []int{}) -> (path: [][2]f32, ok: bool) {
    context.allocator = allocator

    start := start
    end := end

    start_convex, start_overlaps := mesh_overlap_point(mesh, start, exclude)
    if !start_overlaps do start_convex = get_nearest_polygon(mesh.vertex_convexes, start, exclude)

    end_convex, end_overlaps := mesh_overlap_point(mesh, end, exclude)
    if !end_overlaps do end_convex = get_nearest_polygon(mesh.vertex_convexes, end, exclude)

    if start_convex == -1 || end_convex == -1 do return

    if start_convex == end_convex {
        path = make([][2]f32, 2, allocator)
        path[0] = start
        path[1] = end
        return path, true
    }

    // override the centres for the start and end, so we get a better path
    start_middle := mesh.convex_centres[start_convex]
    end_middle :=   mesh.convex_centres[end_convex]

    mesh.convex_centres[start_convex] = start
    mesh.convex_centres[end_convex] = end

    index_path := mesh_calculate_path(mesh, start_convex, end_convex, exclude) or_return

    // reset back to what it was
    mesh.convex_centres[start_convex] = start_middle
    mesh.convex_centres[end_convex] =   end_middle

    path = mesh_string_pull_path(mesh, index_path, start, end)
    return path, true
}

mesh_string_pull_path :: proc(mesh: ^Mesh, index_path:[]int, start, end: [2]f32) -> [][2]f32 {

    if len(index_path) < 2 {
        empty_path := make([][2]f32, 2)
        empty_path[0] = start
        empty_path[1] = end
        return empty_path
    }

    // calculate edges
    edges : [dynamic][2][2]f32
    append(&edges, [2][2]f32 { start, start })
    for i in 0..<len(index_path) - 1{
        edge := get_edge_between(mesh, index_path[i], index_path[i + 1])
        append(&edges, [2][2]f32{edge.x, edge.y})
    }
    append(&edges, [2][2]f32{ end, end })

    first_edge := edges[0]
    funnel_apex, funnel_left, funnel_right :[2]f32 = first_edge.x, first_edge.x, first_edge.x
    apex_index, left_index, right_index: int = 0, 0, 0

    tri_area :: proc(a, b, c: [2]f32) -> f32 {
        return linalg.cross(b - a, c - a)
    }

    path: [dynamic][2]f32
    append(&path, funnel_apex)

    for i := 1; i < len(edges); i += 1 {
        edge := edges[i]
        left := edge.x
        right := edge.y

        if tri_area(funnel_apex, funnel_left, left) >= 0.0 {
            if funnel_apex == funnel_left || tri_area(funnel_apex, funnel_right, left) < 0. {
                funnel_left = left
                left_index = i
            }
            else {
                append(&path, funnel_right)
                funnel_apex = funnel_right
                apex_index = right_index

                funnel_left = funnel_apex
                funnel_right = funnel_apex
                left_index = apex_index
                right_index = apex_index

                i = apex_index
                continue
            }
    }

        if tri_area(funnel_apex, funnel_right, right) <= 0 {
            if funnel_apex == funnel_right || tri_area(funnel_apex, funnel_left, right) > 0. {
                funnel_right = right
                right_index = i
            }
            else {
                append(&path, funnel_left)
                funnel_apex = funnel_left
                apex_index = left_index

                funnel_left = funnel_apex
                funnel_right = funnel_apex
                left_index = apex_index
                right_index = apex_index

                i = apex_index
                continue
            }
        }
    }

    append(&path, end)

    return path[:]
}

mesh_calculate_path :: proc(mesh: ^Mesh, start, end: int, exclude := []int {}) -> (path: []int, ok: bool) {

    AStarNode :: struct {
        index: int,
        cost: f32,
    }

    node_compare :: proc(a, b: AStarNode) -> bool {
        return a.cost < b.cost
    }

    mesh_get_distance :: proc(mesh: ^Mesh, a, b: int) -> f32 {
        centre_a, centre_b := mesh.convex_centres[a], mesh.convex_centres[b]
        return distance_squared(centre_a, centre_b)
    }

    navmesh_index_valid :: proc(mesh: ^Mesh, index: int) -> bool {
        if index < 0 || index >= len(mesh.neighbors) do return false
        if len(mesh.neighbors[index]) < 1 do return false
        return true
    }

    if !navmesh_index_valid(mesh, start) || !navmesh_index_valid(mesh, end) do return


    queue: pq.Priority_Queue(AStarNode)
    pq.init(&queue, node_compare, pq.default_swap_proc(AStarNode))
    pq.push(&queue, AStarNode{start, 0.})

    visitors: map[int]int //where each point has come from (shortest path)
    visitors[start] = start

    current_cost: map[int]f32
    current_cost[start] = 0

    found_path: bool

    for pq.len(queue) > 0 {
        current := pq.pop(&queue).index

        if current == end {
            found_path = true
            break
        }

        neighbors :[]int = mesh.neighbors[current][:]
        for n in neighbors {
            if slice.contains(exclude, n) do continue
            step_cost := mesh_get_distance(mesh, current, n)
            new_cost := current_cost[current] + step_cost

            this_cost, next_exists := current_cost[n]

            if !next_exists || new_cost < this_cost {
                current_cost[n] = new_cost

                distance := mesh_get_distance(mesh, n, end)
                pq.push(&queue, AStarNode{n, new_cost + distance})

                visitors[n] = current
            }
        }
    }

    if !found_path do return

    reverse_path: [dynamic]int
    current := end

    for current != start {
        append(&reverse_path, current)
        current, ok = visitors[current]
        assert(ok)
    }
    append(&reverse_path, start)

    slice.reverse(reverse_path[:])
    return reverse_path[:], true
}

points_index_to_vertex :: proc(indicies: []int, points: [][2]f32, allocator := context.temp_allocator) -> (verticies: [][2]f32) {
    output := make([][2]f32, len(indicies), allocator)
    for index, i in indicies {
        output[i] = points[index]
    }
    return output[:]
}

mesh_overlap_point :: proc(mesh: ^Mesh, point: [2]f32, exclude := []int{}) -> (convex_index: int, found: bool) {
    for index_triangle, i in mesh.triangles {
        if point_in_triangle(point, mesh.vertex_triangles[i]){
            convex_index := mesh.triangle_to_convex[i]
            if slice.contains(exclude, convex_index) do return
            return convex_index, true
        }
    }
    return
}
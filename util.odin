package navmesh

import "base:intrinsics"
import "core:math"
import "core:slice"
import "core:math/linalg"
import ba "core:container/bit_array"

Polygon ::  [][2]f32
Triangle :: [3][2]f32
Rect ::     [4]f32
Circle :: struct {
    centre: [2]f32,
    radius: f32,
}

// intersection tests
point_in_triangle :: proc(point: [2]f32, triangle: [3][2]f32) -> bool {
    x_y := triangle.y - triangle.x
    x_z := triangle.z - triangle.x
    x_p := point - triangle.x

    axes_cross := linalg.cross(x_y, x_z)

    w1 := linalg.cross(x_y, x_p) / axes_cross
    w2 := linalg.cross(x_p, x_z) / axes_cross

    return w1 > 0 && w2 > 0 && w1 + w2 < 1
}

lines_intersect :: proc(a, b: [2][2]f32) -> bool #no_bounds_check {
    cross :: proc "contextless" (line_a, line_b: [2][2]f32) -> bool #no_bounds_check {
        a_dir := line_a[1] - line_a[0]
        cross_a := linalg.cross(a_dir, line_b[0] - line_a[0]) < 0
        cross_b := linalg.cross(a_dir, line_b[1] - line_a[0]) < 0
        return cross_a != cross_b
    }
    return cross(a,b) && cross(b,a)
}

lines_intersection :: proc(a, b: [2][2]f32) -> (intersection: [2]f32, intersects: bool) {
    d_a := a.y - a.x
    d_b := b.y - b.x

    offset := b.x - a.x

    denom := linalg.cross(d_a, d_b)

    t := linalg.cross(offset, d_b) / denom
    u := linalg.cross(offset, d_a) / denom

    intersects = t > 0 && t < 1 && u > 0 && u < 1
    intersection = a.x + d_a * t
    return
}

// misc maths

distance_squared :: proc "contextless" (a, b: $V/[$N]$E) -> E where intrinsics.type_is_numeric(E) {
    diff := b - a
    return diff.x * diff.x + diff.y * diff.y
}

// polygon stuff

combine_polygons :: proc(polygons: []Polygon, allocator := context.allocator) -> (Polygon, [][2]int){
    points: [dynamic][2]f32
    points.allocator = allocator

    constraints: [dynamic][2]int
    constraints.allocator = allocator

    for poly in polygons {
        if len(poly) <= 2 do continue
        offset := len(points)
        for p, i in poly {
            edge := [2]int {
                offset + i,
                offset + ((i + 1) % len(poly))
            }
            append(&constraints, edge)
            append(&points, p)
        }
    }
    return points[:], constraints[:]
}

get_nearest_edge :: proc(points: [][2]f32, point: [2]f32) -> (distance: f32, edge_index: int, point_on_edge: [2]f32){
    distance = math.INF_F32

    for i in 0..<len(points){
        edge := get_edge(points, i)

        //distance : f32 = 0
        edge_displacement := edge.y - edge.x
        point_displacement := point - edge.x
        edge_length := linalg.length(edge_displacement)
        shadow_proportion := linalg.dot(edge_displacement, point_displacement) / edge_length
        shadow_proportion = linalg.clamp(shadow_proportion, 0, edge_length)
        edge_point := edge.x + (edge_displacement / edge_length * shadow_proportion)

        current_distance := linalg.distance(point, edge_point)
        if current_distance < distance {
            edge_index = i
            distance = current_distance
            point_on_edge = edge_point
        }
    }
    return
}

get_nearest_polygon :: proc(polygons: [][][2]f32, point: [2]f32, exclude: []int = {}) -> (index: int){
    distance := math.INF_F32
    index = -1
    for polygon, i in polygons {
        if slice.contains(exclude, i) do continue
        current_distance, current_edge_index, current_point_on_edge := get_nearest_edge(polygon, point)
        if current_distance < distance {
            distance = current_distance
            index = i
        }
    }
    return
}

get_nearest_edge_polys :: proc(polygons: [][][2]f32, point: [2]f32, exclude: []int = {}) -> (distance: f32, edge_index: int, point_on_edge: [2]f32){
    distance = math.INF_F32
    for polygon, i in polygons {
        if slice.contains(exclude, i) do continue
        current_distance, current_edge_index, current_point_on_edge := get_nearest_edge(polygon, point)
        if current_distance < distance {
            distance = current_distance
            edge_index = current_edge_index
            point_on_edge = current_point_on_edge
        }
    }
    return
}

// polygon decomposition

triangles_to_convex_polys :: proc(triangles: [][3]int, points: [][2]f32, max_edges: int = max(int), allocator := context.temp_allocator) -> (point_indices: [][]int, triangle_indices: [][]int) {

    polys_share_edge :: proc(a, b: []int) -> (edge_on_a, edge_on_b: int, share: bool) {
        for i in 0..<len(a) {
            edge_a := [2]int { a[i], a[(i + 1) % len(a)] }
            for j in 0..<len(b) {
                edge_b := [2]int { b[(j + 1) % len(b)], b[j] }
                if edge_a == edge_b do return i, j, true
            }
        }
        return
    }

    used_triangles: ba.Bit_Array
    ba.init(&used_triangles, len(triangles), 0, context.temp_allocator)
    convexes := make([dynamic][]int, allocator)

    convex_triangles: [dynamic][]int

    for &a, i in triangles {

        if ba.get(&used_triangles, i) do continue

        triangles_in_convex: [dynamic]int
        triangles_in_convex.allocator = allocator

        ba.set(&used_triangles, i, true)
        append(&triangles_in_convex, i)

        current_convex := make([dynamic]int, allocator)
        append(&current_convex, ..a[:])

        other_triangles: for j := 0; j < len(triangles); j += 1 {
            b := &triangles[j]
            if i == j do continue
            if ba.get(&used_triangles, j) do continue
            edge_on_a, edge_on_b := polys_share_edge(current_convex[:], b[:]) or_continue
            corners: [2][3]int
            {
                prev := current_convex[(edge_on_a - 1) %% len(current_convex)]
                current := current_convex[edge_on_a]
                next := b[(edge_on_b + 2) % 3]
                corners[0] = { prev, current, next }
            }
            {
                prev := b[(edge_on_b - 1) %% 3]
                current := b[edge_on_b]
                next := current_convex[(edge_on_a + 2) % len(current_convex)]
                corners[1] = { prev, current, next }
            }
            // leave if the resulting polygon would be concave
            for corner in corners {
                if linalg.cross(points[corner.x] - points[corner.y], points[corner.z] - points[corner.y]) < 0 do continue other_triangles
            }

            inject_at_elems(&current_convex, (edge_on_a + 1) % len(current_convex), corners[0][2])
            ba.set(&used_triangles, j, true)

            append(&triangles_in_convex, j)

            if len(current_convex) >= max_edges do break
            j = -1 // restart
        }
        append(&convexes, current_convex[:])
        append(&convex_triangles, triangles_in_convex[:])
    }

    return convexes[:], convex_triangles[:]
}

index_to_vertex :: proc(indices: [$N]int, points: [][2]f32) -> (vertices: [N][2]f32) {
    for index, i in indices do vertices[i] = points[index]
    return
}

index_to_vertex_dynamic :: proc(indices: []int, points: [][2]f32, allocator := context.allocator) -> (vertices: [][2]f32) {
    vertices = make([][2]f32, len(indices), allocator)
    for index, i in indices do vertices[i] = points[index]
    return
}

points_centre :: proc(points: [][2]f32) -> (centre: [2]f32) {
    for p in points do centre += p
    centre /= f32(len(points))
    return
}

get_edge :: #force_inline proc "contextless" (points: [][2]f32, i: int) -> [2][2]f32 {
    return { points[i], points[(i + 1) % len(points)] }
}
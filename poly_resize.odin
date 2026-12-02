package navmesh

import "core:slice"
import "core:math/linalg"

shrink_polygon :: proc(points: [][2]f32, distance: f32){

    normals := make([][2]f32, len(points), context.temp_allocator)

    for i in 0..<len(points) {
        vertex_z := points[(i - 1) %% len(points)]
        vertex_a := points[i]
        vertex_b := points[(i + 1) % len(points)]

        tangent := -linalg.normalize0(linalg.normalize0(vertex_b - vertex_a) + linalg.normalize0(vertex_a - vertex_z))
        normal := [2]f32{-tangent.y, tangent.x}
        normals[i] = normal
    }

    for i in 0..<len(points){
        points[i] -= (normals[i] * distance)
    }
}

shrink_merge :: proc(points: [][2]f32, distance: f32, allocator := context.allocator) -> [][2]f32 {

    shrunk := slice.clone(points, context.temp_allocator)
    shrink_polygon(shrunk, distance)

    slice.reverse(shrunk)
    merged_reverse := merge_overlapping(shrunk, context.temp_allocator)
    slice.reverse(merged_reverse)
    merged := merge_overlapping(merged_reverse, allocator)
    return merged
}

merge_overlapping :: proc(points: [][2]f32, allocator := context.allocator) -> [][2]f32 {

    merged: [dynamic][2]f32
    merged.allocator = allocator

    for i := 0; i < len(points); i += 1 {

        append(&merged, points[i])

        for j := i + 2; j < len(points); j += 1 {
            edge_a := get_edge(points, i)
            edge_b := get_edge(points, j)

            if edge_a.x == edge_b.x || edge_a.y == edge_b.y || edge_a.x == edge_b.y || edge_a.y == edge_b.x do continue

            intersection := lines_intersection(edge_a, edge_b) or_continue

            append(&merged, intersection)
            i = j
            break
        }
    }
    return merged[:]
}
package navmesh

import "base:runtime"
import "core:math/linalg"
import "core:fmt"
import "core:slice"
import dl "delaunator"

Triangulation :: struct {
    triangles: [dynamic][3]int,
    half_edges: [dynamic][3]int,
    points: [][2]f32
}

link_triangle :: proc(ctx: ^Triangulation, triangle_index: int, adjacent: [3]int){
    for i in 0..<3 {
        ctx.half_edges[triangle_index][i] = adjacent[i]
        if adjacent[i] == -1 do continue
        adjacent_triangle :=    adjacent[i] / 3
        adjacent_edge :=        adjacent[i] % 3
        ctx.half_edges[adjacent_triangle][adjacent_edge] = triangle_index * 3 + i
    }
}

constrained_delauney :: proc(points: [][2]f32, constraints: [][2]int, allocator := context.allocator) -> (triangles: [][3]int){

    dl_tri: dl.Triangulation
    {
        context.allocator = allocator
        dl_tri = dl.triangulate(points)
    }
    tri := Triangulation {
        triangles = reinterpret_dynamic([dynamic][3]int, dl_tri.triangles),
        half_edges = reinterpret_dynamic([dynamic][3]int, dl_tri.halfedges),
        points = points
    }

    constrain(&tri, constraints)
    return tri.triangles[:]
}

constrain :: proc(ctx: ^Triangulation, constraints: [][2]int){

    edge_exists :: proc(triangles: [][3]int, edge: [2]int) -> (half_edge: int, exists: bool) {
        for &triangle, t in triangles {
            for i in 0..<len(triangle){
                a := triangle[i]
                b := triangle[(i + 1) % 3]
                if edge == { a, b } do return t * 3 + i, true
            }
        }
        return -1, false
    }

    colliding_edges :: proc(ctx: ^Triangulation, edge: [2]int) -> [dynamic]int {
        vertex_edge: [2][2]f32
        for &p, i in vertex_edge {
            p = ctx.points[edge[i]]
        }

        colliding := make([dynamic]int, context.temp_allocator)

        iterations: int

        walk_triangles: for i := 0; i <len(ctx.triangles); {

            iterations += 1
            if iterations > 1000000 {
                fmt.println("max iterations")
                break
            }

            triangle := ctx.triangles[i]

            if len(colliding) == 0 {
                if !slice.contains(triangle[:], edge[0]){
                    i += 1
                    continue walk_triangles
                }
            }

            for j in 0..<3 {
                index_a, index_b := triangle[j], triangle[(j + 1) % 3]
                indexes := []int { index_a, index_b }
                if slice.contains(indexes, edge.x) do continue
                if slice.contains(indexes, edge.y) do break walk_triangles
                tri_edge := [2][2]f32 { ctx.points[index_a], ctx.points[index_b] }
                if linalg.cross(tri_edge.y - tri_edge.x, vertex_edge.y - tri_edge.x) < 0 do continue

                if !lines_intersect({tri_edge.x, tri_edge.y}, {vertex_edge.x, vertex_edge.y}) do continue

                append(&colliding, i * 3 + j)
                adjacent := ctx.half_edges[i][j]
                if adjacent == -1 do break walk_triangles
                i = adjacent / 3
                continue walk_triangles
            }
            i += 1
        }

        return colliding
    }

    for edge in constraints {

        vertex_edge: [2][2]f32
        for &p, i in vertex_edge do p = ctx.points[edge[i]]

        if _, exists := edge_exists(ctx.triangles[:], edge); exists {
            continue
        }
        edges := colliding_edges(ctx, edge)
        iterations: int

        for len(edges) > 0 {

            iterations += 1
            if iterations > 20000 {
                fmt.println("edge loop max iterations")
                break
            }

            colliding_edge := pop_front(&edges)
            swapped, _, _ := swap_diagonal(ctx, colliding_edge)
            if swapped {
                edges = colliding_edges(ctx, edge)
                continue
            }
        }
    }

    for edge in constraints {
        half_edge, exists := edge_exists(ctx.triangles[:], edge)
        if !exists do continue

        adjacent := ctx.half_edges[half_edge / 3][half_edge % 3]
        if adjacent == -1 do continue

        to_remove := make([dynamic]int, context.temp_allocator)
        to_check :=  make([dynamic]int, context.temp_allocator)

        append(&to_check, adjacent / 3)

        for len(to_check) > 0 {
            triangle := pop(&to_check)
            if slice.contains(to_remove[:], triangle) do continue
            append(&to_remove, triangle)
            adjacency := ctx.half_edges[triangle]
            for adjacent_edge in adjacency {
                if adjacent_edge == -1 do continue
                point_indexes := half_edge_to_point_indexes(ctx, adjacent_edge)
                if slice.contains(constraints, point_indexes) do continue
                append(&to_check, adjacent_edge / 3)
            }
        }

        #reverse for _, i in ctx.triangles {
            if !slice.contains(to_remove[:], i) do continue
            remove_triangle(ctx, i)
        }
    }
}

half_edge_to_point_indexes :: proc(ctx: ^Triangulation, half_edge: int) -> [2]int {
    side := half_edge % 3
    triangle := ctx.triangles[half_edge / 3]
    return { triangle[side], triangle[(side + 1) % 3] }
}

swap_diagonal :: proc(ctx: ^Triangulation, edge: int) -> (swapped: bool, t1, t2: int) {

    t1 = edge / 3
    t1_edge := edge % 3

    triangle_a := ctx.triangles[t1]

    adjacent_a := ctx.half_edges[t1]

    if adjacent_a[t1_edge] == -1 do return

    t2 =       adjacent_a[t1_edge]  / 3
    t2_edge :=  adjacent_a[t1_edge]  % 3

    triangle_b := ctx.triangles[t2]
    adjacent_b := ctx.half_edges[t2]

    quad := [4]int { triangle_a[(t1_edge + 1) % 3], triangle_a[(t1_edge + 2) % 3], triangle_a[t1_edge], triangle_b[(t2_edge + 2) % 3] }
    quad_verts: [4][2]f32
    for &v, i in quad_verts {
        v = ctx.points[quad[i]]
    }

    for i in 0..<4{
        a := quad_verts[(i - 1) %% 4]
        b := quad_verts[i]
        c := quad_verts[(i + 1) % 4]
        if linalg.cross(a - b, c - b) < 0 do return
    }

    ctx.triangles[t1] = { quad[1], quad[2], quad[3] }
    {
        new_adjacency := [3]int {
            adjacent_a[(t1_edge + 2) % 3],
            adjacent_b[(t2_edge + 1) % 3],
            t2 * 3 + 2
        }
        link_triangle(ctx, t1, new_adjacency)
    }

    ctx.triangles[t2] = { quad[3], quad[0], quad[1] }
    {
        new_adjacency := [3]int {
            adjacent_b[(t2_edge + 2) % 3],
            adjacent_a[(t1_edge + 1) % 3],
            t1 * 3 + 2
        }
        link_triangle(ctx, t2, new_adjacency)
    }
    swapped = true
    return
}

remove_triangle :: proc(ctx: ^Triangulation, i: int){
    remap_triangle :: proc(ctx: ^Triangulation, from, to: int, clear: bool = false){
        for &adjacency in ctx.half_edges {
            for &v in adjacency {
                tri := v / 3
                if tri != from do continue
                if clear {
                    v = -1
                    continue
                }
                edge := v % 3
                v = to * 3 + edge
            }
        }
    }

    n := len(ctx.triangles) - 1
    remap_triangle(ctx, i, -1, clear = true)
    remap_triangle(ctx, n, i)
    unordered_remove(&ctx.half_edges, i)
    unordered_remove(&ctx.triangles, i)
}

reinterpret_dynamic :: proc($T: typeid/[dynamic]$U, s: [dynamic]$V) -> [dynamic]U {
    scalar := size_of(U) / size_of(V)
    assert(scalar > 0)
    raw_s := transmute(runtime.Raw_Dynamic_Array)s
    return transmute([dynamic]U)runtime.Raw_Dynamic_Array {
        data = raw_s.data,
        len = raw_s.len / scalar,
        cap = raw_s.cap / scalar,
        allocator = raw_s.allocator
    }
}

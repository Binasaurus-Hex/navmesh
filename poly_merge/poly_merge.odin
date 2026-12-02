package poly_merge

import "base:intrinsics"
import "core:math"
import "core:math/linalg"
import ba "core:container/bit_array"

merge_polys_multiple :: proc(polys: [][][2]f32, allocator := context.temp_allocator) -> [][][2]f32 {

    merge_polys_from :: proc(polys: [][][2]f32, from_poly, from_point: int, ignore: ba.Bit_Array, allocator := context.temp_allocator) -> ([][2]f32, ba.Bit_Array) {

        distance_squared :: proc "contextless" (a, b: $V/[$N]$E) -> E where intrinsics.type_is_numeric(E) {
            diff := b - a
            return diff.x * diff.x + diff.y * diff.y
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

        ignore := ignore

        merged := make([dynamic][2]f32, allocator)

        visited: ba.Bit_Array
        ba.init(&visited, len(polys), 0, context.temp_allocator)

        poly_index, point_index := from_poly, from_point
        point: [2]f32 = polys[poly_index][point_index]

        previous_poly_index, previous_point_index: int = -1, -1

        started: bool

        for {

            ba.set(&visited, poly_index, true)

            if poly_index == from_poly && point_index == from_point && started && point == polys[from_poly][from_point] {
                return merged[:], visited
            }

            started = true

            current_poly := polys[poly_index]

            next_point_index :int = (point_index + 1) % len(current_poly)
            next_point: [2]f32 = current_poly[next_point_index]


            line := [2][2]f32 { point, next_point }

            nearest_intersection: [2]f32
            intersecting_poly_index: int
            intersecting_point_index: int
            intersects: bool
            {
                min_distance: f32 = math.INF_F32
                for poly, i in polys {
                    if i == poly_index do continue

                    if ba.get(&ignore, i) do continue

                    for b, j in poly {

                        if i == previous_poly_index && j == previous_point_index do continue

                        b_edge := [2][2]f32 { poly[j], poly[(j + 1) % len(poly)] }
                        intersection := lines_intersection(b_edge, line) or_continue
                        distance := distance_squared(intersection, point)
                        if distance > min_distance do continue

                        min_distance = distance
                        intersects = true
                        nearest_intersection = intersection
                        intersecting_poly_index = i
                        intersecting_point_index = j
                    }
                }
            }

            append(&merged, point)

            previous_poly_index = poly_index
            previous_point_index = point_index

            point = next_point
            point_index = next_point_index

            if !intersects do continue

            point_index = intersecting_point_index
            poly_index = intersecting_poly_index
            point = nearest_intersection
        }
    }

    bit_array_add :: proc(a: ^ba.Bit_Array, b: ^ba.Bit_Array){
        it := ba.make_iterator(b)
        for index in ba.iterate_by_set(&it) {
            ba.set(a, index, true)
        }
    }

    check_collision_point_poly :: proc(point: [2]f32, points: [][2]f32) -> (collision: bool) {
        if len(points) <= 2 do return
        j: int = len(points) - 1
        for i in 0..<len(points){
            if (points[i].y > point.y) != (points[j].y > point.y) &&
                (point.x < (points[j].x - points[i].x) * (point.y - points[i].y) / (points[j].y - points[i].y) + points[i].x){
                collision ~= true
            }
            j = i
        }
        return
    }

    point_inside_polys :: proc(point: [2]f32, polys: [][][2]f32, exclude_index: int) -> bool {
        for &poly, i in polys {
            if i == exclude_index do continue
            if check_collision_point_poly(point, poly) do return true
        }
        return false
    }

    visited: ba.Bit_Array
    ba.init(&visited, len(polys), 0, context.temp_allocator)

    merged := make([dynamic][][2]f32, allocator)

    for &poly_a, i in polys {
        if ba.get(&visited, i) do continue
        for point, j in poly_a {
            if point_inside_polys(point, polys, i) do continue
            merged_poly, new_visited := merge_polys_from(polys, i, j, visited, allocator)

            bit_array_add(&visited, &new_visited)
            append(&merged, merged_poly)
            break
        }
    }
    return merged[:]
}
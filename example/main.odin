package example

import "core:fmt"
import "core:math/linalg"
import nav ".."
import rl "vendor:raylib"


WINDOW_WIDTH :: 500
WINDOW_HEIGHT :: 500
AGENT_RADIUS :: 20
AGENT_SPEED :: 100

make_box :: proc(centre: [2]f32, size: [2]f32, allocator := context.allocator) -> [][2]f32 {
    points: [dynamic][2]f32
    points.allocator = allocator

    half_size := size / 2

    append(&points, { -half_size.x, -half_size.y })
    append(&points, {  half_size.x, -half_size.y })
    append(&points, {  half_size.x,  half_size.y })
    append(&points, { -half_size.x,  half_size.y })

    for &p in points do p += centre
    return points[:]
}

// drawing utilities

draw_polygon_outline :: proc(points: [][2]f32, color: rl.Color){
    for i in 0..<len(points){
        rl.DrawLineV(points[i], points[(i + 1) % len(points)], color)
    }
}

draw_polygon :: proc(points: [][2]f32, color: rl.Color){
    triangles := nav.constrained_delauney(points, {}, context.temp_allocator)
    for triangle in triangles {
        points := nav.index_to_vertex(triangle, points)
        rl.DrawTriangle(points.x, points.y, points.z, color)
    }
}

draw_path :: proc(path: [][2]f32, color: rl.Color){
    for i in 0..<len(path) - 1{
        rl.DrawLineV(path[i], path[i + 1], color)
    }
}

navmesh_draw :: proc(mesh: nav.Mesh, color: rl.Color){

    for convex, i in mesh.convexes {

        for triangle_index in mesh.convex_to_triangles[i] {

            triangle := mesh.triangles[triangle_index]

            points: [3][2]f32
            for index, i in triangle {
                points[i] = mesh.points[index]
            }

            rl.DrawTriangle(points.x, points.y, points.z, rl.ColorAlpha(color, .2))
        }
        points := nav.index_to_vertex_dynamic(convex, mesh.points, context.temp_allocator)
        draw_polygon_outline(points, color)
    }
}

draw_agent :: proc(position: [2]f32){
    rl.DrawCircleV(position, AGENT_RADIUS, rl.BLACK)
    rl.DrawCircleV(position, AGENT_RADIUS -2, rl.ORANGE)
}

draw_target :: proc(position: [2]f32){
    rl.DrawCircleV(position, 10, rl.BLACK)
    rl.DrawCircleV(position, 10 -2, rl.RED)
}

main :: proc(){


    // construct the area, obstacles, and navmesh
    size := [2]f32 { WINDOW_WIDTH, WINDOW_HEIGHT }

    BOX_SIZE :: WINDOW_WIDTH - 40
    middle := size / 2

    area := make_box(middle, { BOX_SIZE, BOX_SIZE })

    left_obstacle   := make_box(middle - { 100, 0 }, { 100, 100 })
    right_obstacle  := make_box(middle + { 100, 0 }, { 150, 80 })
    top_obstacle := [][2]f32 {
        { 240, 70 }, { 280, 80 }, { 270, 90 }
    }

    obstacles := [][][2]f32 {
        left_obstacle, right_obstacle, top_obstacle
    }
    navmesh := nav.mesh_make_from_area_obstacles(area, obstacles, AGENT_RADIUS + 10)

    agent_position: [2]f32 = { 100, 100 }

    target_position := agent_position


    // raylib init
    rl.InitWindow(WINDOW_WIDTH, WINDOW_HEIGHT, "navmesh example")

    for !rl.WindowShouldClose(){
        rl.BeginDrawing()

        rl.ClearBackground({})

        draw_polygon(area, rl.DARKBLUE)
        for obstacle in obstacles {
            draw_polygon(obstacle, rl.BLUE)
        }

        navmesh_draw(navmesh, rl.ORANGE)

        if rl.IsMouseButtonDown(.LEFT){
            target_position = rl.GetMousePosition()
        }

        draw_agent(agent_position)
        draw_target(target_position)

        path, ok := nav.mesh_smooth_path_nearest(&navmesh, agent_position, target_position, context.temp_allocator)

        if ok {
            draw_path(path, rl.WHITE)

            if len(path) > 1 {
                direction := linalg.normalize0(path[1] - path[0])
                agent_position += direction * AGENT_SPEED * rl.GetFrameTime()
            }
        }

        rl.DrawText("click to move the agent's target position!", 0, 0, 20, rl.WHITE)

        rl.EndDrawing()

        free_all(context.temp_allocator)
    }
}
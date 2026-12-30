#!/usr/bin/env python
# coding: utf-8

######################################################################################################3####
#      
#  Mesh generation functions. Uses NGSolve to create meshes for various geometries.
#
######################################################################################################3####

import numpy as np
from ngsolve import *
from ngsolve.webgui import Draw
from netgen.geom2d import unit_square
from netgen.geom2d import SplineGeometry


def sector_mesh( radius=1.0, total_angle=250.0, maxh=0.1):
    num_segments = 3     # boundary in 3 pieces
    total_rad = np.radians(total_angle)
    seg_rad = total_rad / num_segments
    geo = SplineGeometry()

    # --- 1. Add Points ---
    p_origin = geo.AppendPoint(0, 0)

    # Generate points along the outer arc
    arc_points = []
    for i in range(num_segments + 1):
        angle = i * seg_rad
        x = radius * np.cos(angle)
        y = radius * np.sin(angle)
        p = geo.AppendPoint(x, y)
        arc_points.append(p)

    # --- 2. Add Boundary Segments ---
    # Straight line from origin to the start of the arc
    geo.Append(["line", p_origin, arc_points[0]], bc="inner_start")

    # Loop to create each arc segment using 'spline3'
    for i in range(num_segments):
        p_start = arc_points[i]
        p_end = arc_points[i+1]
        
        # Calculate angles for this specific segment
        angle_start = i * seg_rad
        angle_mid = angle_start + (seg_rad / 2.0)
        
        # Control point formula to maintain a perfect circular radius
        # It sits along the mid-angle, scaled out by 1 / cos(half_segment_angle)
        control_dist = radius / np.cos(seg_rad / 2.0)
        cx = control_dist * np.cos(angle_mid)
        cy = control_dist * np.sin(angle_mid)
        p_control = geo.AppendPoint(cx, cy)
        
        # Append the curved chunk
        geo.Append(["spline3", p_start, p_control, p_end], bc="outer_arc")

    # Straight line from the end of the arc back to the origin
    geo.Append(["line", arc_points[-1], p_origin], bc="inner_end")

    # --- 3. Mesh Generation ---
    mesh = Mesh(geo.GenerateMesh(maxh=0.1))
    mesh.Curve(3)  # Projects high-order elements to the true curved boundary
    return mesh


def square_mesh( maxh=0.1):
    mesh = Mesh(unit_square.GenerateMesh(maxh))
    return mesh


def disk_mesh(radius=1.0, maxh=0.1):
    """Mesh a disk centered at the origin with boundary named 'outer_arc'."""
    if not np.isfinite(radius) or radius <= 0:
        raise ValueError("radius must be finite and positive.")

    geo = SplineGeometry()
    geo.AddCircle((0, 0), radius, bc="outer_arc")
    mesh = Mesh(geo.GenerateMesh(maxh=maxh))
    mesh.Curve(3)
    return mesh


def quad_mesh( quad=[(1,-1),(0,0),(-1,-1),(0,2)], maxh=0.1):
    """Mesh a quadrilateral given four (x, y) corners, listed in the order
    one encounters them when walking along the boundary counter-clockwise.
    """
    points = np.asarray(quad, dtype=float)
    if points.shape != (4, 2) or not np.isfinite(points).all():
        raise ValueError("Expected four finite (x, y) points.")

    # A simple quadrilateral has at least three turns in the same direction.
    edges = np.roll( points, -1, axis=0) - points
    dx, dy = edges.T
    turns = dx*np.roll(dy,-1) - dy*np.roll(dx, -1)
    if np.any(turns == 0):
        raise ValueError("Corners must be distinct with no three collinear.")
    n_left = np.count_nonzero(turns > 0)
    if n_left == 2:
        raise ValueError("Edges cross. Supply corners in perimeter order.")

    geo = SplineGeometry()
    vertices = [geo.AppendPoint(x, y) for x, y in points]
    for i in range(4):
        start, end = vertices[i], vertices[(i + 1) % 4]
        if n_left < 2:  # Keep the interior to the left of each segment.
            start, end = end, start
        geo.Append(["line", start, end], bc=f"edge{i + 1}")

    return Mesh(geo.GenerateMesh(maxh=maxh))


def refine_at_corner(mesh, corner=(0, 0), radius=0.4, levels=5, ratio=0.5):
    """
    Locally refine a triangular mesh around a corner.
        corner : tuple coordinates of the corner,
        radius : initial refinement radius.
        levels : number of refinement steps.
        ratio : radius reduction factor per step.
    """

    x0, y0 = corner
    for j in range(levels):
        r = radius * ratio**j
        for el in mesh.Elements():
            refine = False
            for v in el.vertices:
                x, y = mesh[v].point
                if (x-x0)**2 + (y-y0)**2 <= r**2:
                    refine = True
                    break
            mesh.SetRefinementFlag(el, refine)
        mesh.Refine()
    return mesh





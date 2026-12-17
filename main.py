"""Fastest maze shortest-path solver.

Reads every maze in the single /input/<id>.in file (mazes separated by one
empty line) and writes one answer per maze to /output/<id>.out: the number
of moves in a shortest S-to-E path, or -1 when E is unreachable.

Three routes, picked by a C-speed wall count on larger mazes:

* No walls at all: the answer is the Manhattan distance.
* Walls on under ~4% of cells: A* with the Manhattan estimate. A step
  changes g+h by 0 (toward E) or +2 (away), so the priority queue is just
  buckets by f, only the current and next ever receiving pushes; entries
  pack (position, g) into one int. On a near-open grid this walks a thin
  corridor instead of flooding the whole diamond a plain search covers.
* Otherwise: bidirectional breadth-first search, one level at a time,
  always expanding the smaller frontier. Open cells are '.' (46); cells
  reached from S are marked 1 and cells reached from E are marked 2 in
  place. When an expanding frontier steps next to a cell the other side
  has reached, that cell sits exactly on the other frontier (anything
  closer would already have swallowed the expanding cell), so the answer
  is the sum of the two frontier depths plus the joining step.

Each maze is copied into a bytearray padded with a wall row above and
below; the newline at each row's end acts as the right-hand wall and the
previous row's newline as the left-hand wall, so neighbour steps never
need bounds checks and never wrap around an edge.
"""

import os


def astar(grid, stride, start, goal, ecol, erow):
    """A* over the padded grid; erow/ecol locate E in padded coordinates."""
    dist = [-1] * len(grid)
    dist[start] = 0
    srow, scol = divmod(start, stride)
    buckets = [[start << 19]]
    cur = 0
    while cur < len(buckets):
        bucket = buckets[cur]
        if bucket and cur + 1 == len(buckets):
            buckets.append([])
        nxt = buckets[cur + 1] if cur + 1 < len(buckets) else []
        push_here = bucket.append
        push_next = nxt.append
        while bucket:
            entry = bucket.pop()
            pos = entry >> 19
            g = entry & 524287
            if grid[pos] == 1 or dist[pos] != g:
                continue
            if pos == goal:
                return g
            grid[pos] = 1
            row, col = divmod(pos, stride)
            ng = g + 1
            packed = ng  # low bits of every entry pushed from here
            q = pos - 1
            cell = grid[q]
            if cell != 35 and cell != 10 and cell != 1:
                if dist[q] < 0 or ng < dist[q]:
                    dist[q] = ng
                    if col > ecol:
                        push_here((q << 19) | packed)
                    else:
                        push_next((q << 19) | packed)
            q = pos + 1
            cell = grid[q]
            if cell != 35 and cell != 10 and cell != 1:
                if dist[q] < 0 or ng < dist[q]:
                    dist[q] = ng
                    if col < ecol:
                        push_here((q << 19) | packed)
                    else:
                        push_next((q << 19) | packed)
            q = pos - stride
            cell = grid[q]
            if cell != 35 and cell != 10 and cell != 1:
                if dist[q] < 0 or ng < dist[q]:
                    dist[q] = ng
                    if row > erow:
                        push_here((q << 19) | packed)
                    else:
                        push_next((q << 19) | packed)
            q = pos + stride
            cell = grid[q]
            if cell != 35 and cell != 10 and cell != 1:
                if dist[q] < 0 or ng < dist[q]:
                    dist[q] = ng
                    if row < erow:
                        push_here((q << 19) | packed)
                    else:
                        push_next((q << 19) | packed)
        cur += 1
    return -1


def solve(maze):
    """Shortest S-to-E move count for one maze (bytes, rows joined by LF)."""
    width = maze.find(b"\n")
    if width < 0:
        width = len(maze)
    stride = width + 1
    if len(maze) > 4096:
        walls = maze.count(35)
        if walls == 0:
            srow, scol = divmod(maze.find(83), stride)
            erow, ecol = divmod(maze.find(69), stride)
            return abs(srow - erow) + abs(scol - ecol)
    else:
        walls = -1
    pad = b"#" * stride
    grid = bytearray(pad + maze + b"\n" + pad)
    start = grid.find(83)  # 'S'
    goal = grid.find(69)  # 'E'
    if 0 < walls * 25 < len(maze):
        erow, ecol = divmod(goal, stride)
        return astar(grid, stride, start, goal, ecol, erow)
    grid[start] = 1
    grid[goal] = 2
    front_s = [start]
    front_e = [goal]
    depth_s = 0
    depth_e = 0
    while front_s and front_e:
        if len(front_s) <= len(front_e):
            nxt = []
            append = nxt.append
            for pos in front_s:
                q = pos - 1
                cell = grid[q]
                if cell == 46:
                    grid[q] = 1
                    append(q)
                elif cell == 2:
                    return depth_s + depth_e + 1
                q = pos + 1
                cell = grid[q]
                if cell == 46:
                    grid[q] = 1
                    append(q)
                elif cell == 2:
                    return depth_s + depth_e + 1
                q = pos - stride
                cell = grid[q]
                if cell == 46:
                    grid[q] = 1
                    append(q)
                elif cell == 2:
                    return depth_s + depth_e + 1
                q = pos + stride
                cell = grid[q]
                if cell == 46:
                    grid[q] = 1
                    append(q)
                elif cell == 2:
                    return depth_s + depth_e + 1
            front_s = nxt
            depth_s += 1
        else:
            nxt = []
            append = nxt.append
            for pos in front_e:
                q = pos - 1
                cell = grid[q]
                if cell == 46:
                    grid[q] = 2
                    append(q)
                elif cell == 1:
                    return depth_s + depth_e + 1
                q = pos + 1
                cell = grid[q]
                if cell == 46:
                    grid[q] = 2
                    append(q)
                elif cell == 1:
                    return depth_s + depth_e + 1
                q = pos - stride
                cell = grid[q]
                if cell == 46:
                    grid[q] = 2
                    append(q)
                elif cell == 1:
                    return depth_s + depth_e + 1
                q = pos + stride
                cell = grid[q]
                if cell == 46:
                    grid[q] = 2
                    append(q)
                elif cell == 1:
                    return depth_s + depth_e + 1
            front_e = nxt
            depth_e += 1
    return -1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        data = handle.read()
    if data.endswith(b"\n"):
        data = data[:-1]
    answers = [str(solve(maze)) for maze in data.split(b"\n\n")]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as handle:
        handle.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()

# Fuzzy Inverted Pendulum

A fuzzy logic controller that balances an inverted pendulum on a moving cart (the cart-pole problem), with a real-time SDL_bgi animation and an exported control surface.

## How it works

The controller follows Yamakawa's composite-input design. The four state variables are folded into two inputs:

```
X = A·θ + B·θ̇        (pole angle and angular velocity)
Y = C·x + D·ẋ        (cart position and velocity)
```

with `A = 21.0`, `B = 1.15`, `C = 2.0`, `D = 2.0`.

* **Fuzzification**: each input has five trapezoidal sets (NL, NS, ZE, PS, PL) over `[-4, 4]`.
* **Rule base**: a 5 × 5 table maps every (X, Y) pair to one of nine force terms, from NVL to PVL.
* **Inference**: rule strength is the `min` of the two memberships.
* **Defuzzification**: weighted average of singleton outputs from −150 N to +150 N.

The plant is the classic nonlinear cart-pole model (cart and pole mass 1.1 kg, pole mass 0.1 kg, half-length 0.5 m), integrated with Euler steps of 2 ms.

## Behaviour

Each run starts with the cart 1 m right of centre and the pole at an angle you enter. A run ends when the pole is balanced (angle and cart position both settled near zero), when the pole falls, or when the cart leaves the ±2.1 m track.

A headless sweep of the same dynamics, in 5° steps, gave these results:

* Balanced from every start angle between **−55° and +35°**, in 1.6–11.6 s of simulated time.
* Beyond that range, the corrective push drives the cart off the track within half a second.
* The range is lopsided because the cart starts off-centre: steep positive angles push it toward the near end of the track.

While the animation runs you can disturb the cart by clicking: left click pushes it left, right click pushes it right (arrow keys on Windows).

After the interactive runs, the program samples the controller's output over a 100 × 100 grid of angle × angular velocity. It writes this control surface to `data_angle_vs_angle_dot.txt`; the copy in this repository is sample output.

## Build

Requires a C++14 compiler, **SDL2** and **SDL_bgi** (installed under `/usr/local`).

```bash
make            # macOS / Linux: produces main.out
./main.out
```

On Windows, use `makefile_windows` (MinGW g++ with the bundled BGI `graphics.cpp`).

In the console, enter an initial angle between −60 and 60 degrees. Leave it blank to exit and generate the control surface. Press `Esc` to stop a run.

## Files

| File | Purpose |
|---|---|
| `fuzzylogic.cpp` / `.h` | Membership functions, rule base, inference and defuzzification |
| `main.cpp` | Simulation loop, cart-pole dynamics, input handling and control-surface export |
| `sprites.*`, `transform.*` | Cart and pole drawing; world-to-screen transforms |
| `graphics.*` | BGI graphics for the Windows build |

## Acknowledgements

The fuzzy rule base, membership functions and controller tuning in `fuzzylogic.cpp` are our own work. The simulation framework, animation and graphics come from third-party start-up code, credited in the file headers.

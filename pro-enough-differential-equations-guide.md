# The "Pro Enough" Guide to Differential Equations

**By Sam Posten, ProEnough LLC** · [proenough.com](https://proenough.com) · Edition 1.0 (December 2026) · Free under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)

Welcome! If you've finished a first calculus course, you already know how to take a function and find its rate of change. Differential equations flip that around: someone hands you a *rule about the rate of change* ("the coffee cools faster the hotter it is", "the spring pushes back harder the more you stretch it") and asks you to find the function. That one flip is how physics, biology, chemistry, economics and every branch of engineering write down how things change over time.

**Prerequisite:** this guide assumes **The "Pro Enough" Guide to Calculus** (derivatives, integrals, the chain rule, a little partial-fraction work). The small amount of linear algebra we need (matrices, determinants, eigenvalues) is introduced when it shows up.

You don't need to become a mathematician to use this stuff. You need to be **Pro Enough**: able to read an equation like $m\ddot{x} + c\dot{x} + kx = F(t)$ without flinching, set up a model from a free-body diagram or a "rate in minus rate out" balance, solve the standard cases by hand, check the answer with ten lines of Python, and notice when a result is physically impossible.

The guide has six parts. Part 1 builds the vocabulary and the pictures. Part 2 solves first-order equations by hand and puts them to work on cooling coffee, mixing tanks and populations. Part 3 teaches you to solve anything numerically and to know when the computer is lying. Part 4 covers oscillators, resonance, Laplace transforms and systems of equations. Part 5 is one running project, **Tune a Car Suspension**: you'll build a quarter-car model from free-body diagrams, solve it by hand, hit it with bumps and washboard roads, simulate it, pick a spring and damper, and then add a nonlinear bump stop to see what breaks. Part 6 goes beyond: nonlinear systems, epidemics, chaos, a first look at partial differential equations, feedback control, and a playbook for when your answer is wrong. Every section ends with a short **Try It Yourself** exercise, and Appendix D has the answers.

*Last updated: December 2026. The mathematics here is centuries old and won't change, but Python library APIs (SciPy, SymPy, Matplotlib) do evolve, so if a function signature looks different on your machine, check the current docs.*

---

## Part 1: Speaking the Language

### 1. Why the World Speaks in Rates (and the 90-Second History)

Here's a strange fact about nature: it rarely tells you *where* something will be. It tells you *how fast it's changing right now*, given where it is.

- Newton's second law doesn't say where a ball is. It says the ball's acceleration equals the net force divided by its mass: $\ddot{x} = F/m$.
- A population of bacteria doesn't come with a formula. It comes with a rule: the more bacteria there are, the faster new ones appear, so $\dv{P}{t} = rP$.
- Your savings account doesn't announce your balance in 2040. It says the balance grows at a rate proportional to the balance, plus whatever you deposit: $\dv{B}{t} = rB + d$.
- A hot cup of coffee cools at a rate proportional to how much hotter it is than the room.

Each of those statements is a **differential equation**: an equation that involves an unknown function and one or more of its derivatives. Solving it means finding the function (position over time, population over time, temperature over time) that obeys the rule.

Why does nature talk this way? Because *local rules are easy to know and global answers are hard*. You can measure the force on a satellite right now; nobody can measure its whole future path. The differential equation is the bridge: write down the local rule, and math (or a computer) stitches together the global story.

A good analogy is driving directions. "Go north for 2 miles, then turn left" is a rule about velocity. Follow it from a known starting point and you'll arrive at a known place. Start from a different place and the same directions take you somewhere else. That's exactly the relationship between a differential equation (the directions), an initial condition (the starting point), and the solution (the path you actually drive).

#### The modeling loop

Engineers don't use differential equations to admire them. They use them in a loop:

```mermaid
flowchart TD
    A["Real system"] --> B["Assumptions: what to ignore"]
    B --> C["Write the ODE: forces, balances, rates"]
    C --> D["Solve: by hand or numerically"]
    D --> E["Check: units, limits, data"]
    E -->|"matches"| F["Use it: design, predict, tune"]
    E -->|"doesn't match"| B
```

Notice that most of the skill lives in the boxes *around* "Solve": choosing what to ignore and checking whether the answer is sane. The solving, a computer can mostly do for you.

#### The 90-second history

1. **1660s–1680s:** Newton and Leibniz independently invent calculus; Newton's *Principia* (1687) states the laws of motion, which are differential equations in all but notation. Leibniz gives us $\dv{y}{x}$.
2. **1700s:** the Bernoullis solve the first named equation types, and Leonhard Euler solves constant-coefficient equations with exponentials and invents the numerical method that carries his name.
3. **1800s:** Fourier's work on heat (1822) breaks functions into sine waves; Laplace's integral transform later becomes the engineer's way to turn ODEs into algebra.
4. **1890s–1900s:** Carl Runge and Martin Kutta develop the step-by-step methods inside almost every simulator today.
5. **1963:** Edward Lorenz finds that a three-equation weather model is chaotic, which is why your weather app gets vague after a week or so.

> **Try It Yourself (3 mins):** For each statement, write a differential equation. (a) A radioactive sample loses mass at a rate proportional to the mass $m$ remaining. (b) A rumor spreads at a rate proportional to the product of the number $N$ who have heard it and the number $1000 - N$ who haven't. (c) A falling rock's velocity $v$ changes at rate $g$ minus a drag term proportional to $v$. Don't solve anything yet.

---

### 2. Reading an ODE: Order, Linearity and the Rest of the Vocabulary

Before you can solve differential equations you have to be able to sort them, because the method depends entirely on the type. Think of it like a mechanic who glances at an engine and says "that's a diesel"; the label tells you which tools to reach for.

#### Notation you'll see

For a function $y(t)$, these all mean the same derivatives:

| Leibniz | Prime | Newton (dot) | Read as |
| :--- | :--- | :--- | :--- |
| $\dv{y}{t}$ | $y'$ | $\dot{y}$ | first derivative |
| $\dv[2]{y}{t}$ | $y''$ | $\ddot{y}$ | second derivative |
| $\dv[n]{y}{t}$ | $y^{(n)}$ | (rare) | derivative number $n$ |

Physicists love dots for time derivatives; mathematicians use primes. You'll see both here.

#### ODE or PDE?

An **ordinary differential equation (ODE)** has an unknown function of *one* variable, usually time. A **partial differential equation (PDE)** has an unknown of *several* variables, like temperature $u(x,t)$ along a rod, and involves partial derivatives. Section 35 is your first look at PDEs.

#### Order

The **order** is the highest derivative that appears.

- $y' = -3y$ is first order.
- $m\ddot{x} + c\dot{x} + kx = 0$ is second order.
- $y''' + y = \sin t$ is third order.

Order tells you how many initial conditions you'll need to pin down one specific solution: one for first order (where you start), two for second order (where you start *and* how fast you're moving), and so on.

#### Linear or nonlinear?

This is the big one. An ODE is **linear** if the unknown function and its derivatives appear only to the first power, are never multiplied by each other, and never sit inside another function like $\sin$ or $e^{(\cdot)}$. The *coefficients* can depend on $t$ any way they like. The general linear second-order equation looks like this:

$$
a(t)\,y'' + b(t)\,y' + c(t)\,y = g(t)
$$

| Equation | Linear? | Why |
| :--- | :--- | :--- |
| $y' + t^2 y = e^t$ | Yes | $y$ and $y'$ appear to the first power; $t^2$ and $e^t$ are fine |
| $y' = y^2$ | No | $y$ is squared |
| $\theta'' + \tfrac{g}{L}\sin\theta = 0$ | No | $\theta$ is inside $\sin$ (the real pendulum) |
| $\theta'' + \tfrac{g}{L}\theta = 0$ | Yes | the small-angle pendulum |
| $y\,y' = 1$ | No | $y$ multiplies $y'$ |
| $P' = rP(1 - P/K)$ | No | expands to a $P^2$ term |

Why care? Because **linear equations obey superposition**: if $y_1$ and $y_2$ are solutions of a linear homogeneous equation, so is $c_1y_1 + c_2y_2$. That single property is why linear equations can be solved systematically, and why the whole of Part 4 works. Nonlinear equations generally have no such shortcut, which is why Part 6 leans on pictures and computers.

#### Homogeneous, autonomous, constant-coefficient

- **Homogeneous** (for linear equations): the right-hand side $g(t)$ is zero. No outside forcing; the system is left alone. With $g(t) \ne 0$ it's **nonhomogeneous** or **forced**.
- **Autonomous**: time doesn't appear explicitly, as in $y' = f(y)$. The rules don't change with the clock. $y' = y(1-y)$ is autonomous; $y' = t - y$ is not.
- **Constant-coefficient**: the coefficients $a, b, c$ are plain numbers. The mass-spring-damper is the classic example, and it's the easiest kind of second-order equation to solve.

#### Checking a solution: just plug it in

You never have to trust a claimed solution. Differentiate it and substitute. Is $y = 5e^{-2t}$ a solution of $y' + 2y = 0$?

$$
y' + 2y = -10e^{-2t} + 2\cdot 5e^{-2t} = 0 \quad\checkmark
$$

Is $x = \cos 3t$ a solution of $\ddot{x} + 9x = 0$? We get $\ddot{x} = -9\cos 3t$, so $\ddot{x} + 9x = -9\cos 3t + 9\cos 3t = 0$. Yes. This "plug it back in" check is the single most useful habit in the subject; Section 38 returns to it.

> **Try It Yourself (4 mins):** Classify each by order, linear or nonlinear, and (if linear) homogeneous or not: (a) $y'' + 4y = \cos 2t$; (b) $y' = \sqrt{y}$; (c) $t^2 y'' + t y' - y = 0$; (d) $\dot{x} = x - x^3$. Then check by substitution which of $y = t$, $y = t^2$ and $y = 1/t$ solve (c).

---

### 3. Initial Value Problems and Whether a Solution Even Exists

Most differential equations have infinitely many solutions. The equation $y' = 2t$ is solved by $y = t^2$, $y = t^2 + 1$, $y = t^2 - 7.3$, and every other $y = t^2 + C$. That family is called the **general solution**, and the constant $C$ is the "where did you start?" knob.

An **initial value problem (IVP)** pairs the equation with enough starting information to pick out exactly one member of the family:

$$
y' = 2t, \qquad y(0) = 3 \quad\Longrightarrow\quad y = t^2 + 3
$$

A second-order equation needs two pieces of starting information, usually position and velocity:

$$
\ddot{x} + 9x = 0, \qquad x(0) = 1,\quad \dot{x}(0) = 0
$$

The general solution is $x = A\cos 3t + B\sin 3t$. The first condition gives $A = 1$. Differentiating, $\dot{x} = -3A\sin 3t + 3B\cos 3t$, so $\dot{x}(0) = 3B = 0$ and $B = 0$. The answer is $x = \cos 3t$: let go of a spring from rest at 1 unit and it oscillates forever (no friction in this model).

(A **boundary value problem** instead gives conditions at two different places, like "the rod's temperature is 0 at both ends". These show up with PDEs in Section 35.)

#### Existence and uniqueness, in plain words

Before you spend an hour solving something, it's fair to ask: does a solution exist, and is there only one? For the first-order IVP

$$
y' = f(t, y), \qquad y(t_0) = y_0,
$$

the standard result (usually called the **Picard–Lindelöf theorem**, or the existence and uniqueness theorem) says, roughly:

> If $f$ and $\pdv{f}{y}$ are continuous in some box around the starting point $(t_0, y_0)$, then there is exactly one solution through that point, at least for a little while.

That's the engineer's version; the precise statement and proof are in the books in Appendix C. Three practical consequences:

1. **Solution curves can't cross** (where the theorem applies). If two solutions met at a point, that point would have two solutions through it. This is why slope-field pictures (next section) look so orderly.
2. **"At least for a little while" is a real warning.** Take $y' = y^2$, $y(0) = 1$. Everything is smooth, yet the solution is $y = 1/(1-t)$, which blows up to infinity at $t = 1$. The equation is fine; the solution just leaves the building. Nonlinear equations can do this; linear ones can't (more below).
3. **When the conditions fail, uniqueness can fail too.** Consider $y' = 3y^{2/3}$, $y(0) = 0$. Here $\pdv{f}{y} = 2y^{-1/3}$ is infinite at $y = 0$. Both $y = 0$ and $y = t^3$ solve the problem (check: $(t^3)' = 3t^2 = 3(t^3)^{2/3}$). Physically, this is like a leaky tank that's already empty: from the equation alone you can't tell how long ago it emptied.

For **linear** equations the news is better: if the coefficients and forcing are continuous on an interval, the solution exists and is unique on that *whole* interval. No surprise blow-ups. One more reason engineers love linear models.

> **Try It Yourself (4 mins):** (a) Solve $y' = -y/2$, $y(0) = 4$ by guessing $y = Ce^{kt}$ and finding $C$ and $k$. (b) Show that $y = 1/(1-t)$ satisfies $y' = y^2$ and $y(0) = 1$. (c) Where does the solution of $y' = y^2$, $y(0) = 2$ blow up?

---

### 4. Slope Fields: Seeing the Answer Before You Solve

A first-order equation $y' = f(t, y)$ tells you the slope of the solution at every point of the $(t, y)$ plane. So draw it! At a grid of points, draw a tiny line segment with that slope. The result is a **slope field** (also called a direction field), and solutions are curves that run along the segments, like leaves floating on a stream.

Take $y' = t - y$. At $(0, 0)$ the slope is $0$; at $(2, 0)$ it's $2$; at $(0, 2)$ it's $-2$. Doing that by hand at a few dozen points gives you a remarkably good picture of every solution at once.

![Slope field for y prime equals t minus y, with several solution curves converging onto the dashed line y equals t minus 1](figures/fig01_slope_field.svg)

*Figure 1. The slope field of $y' = t - y$ (gray), several solution curves (blue), and the one through $y(0) = 0$ (green). Every solution is drawn toward the dashed line $y = t - 1$.*

Look at what the picture tells you without any algebra:

- Solutions never cross (Section 3 promised that).
- Whatever the starting value, every solution eventually hugs the line $y = t - 1$. That line has slope 1, and on it $y' = t - (t - 1) = 1$, so it is itself a solution.
- Solutions starting above the line come down to it; those starting below rise to it.

In Section 7 you'll solve this equation exactly and get $y = t - 1 + Ce^{-t}$, which says the same thing: the $Ce^{-t}$ part dies away and leaves $t - 1$. The picture got there first.

#### Drawing one in Python

```python
import numpy as np
import matplotlib.pyplot as plt

t, y = np.meshgrid(np.linspace(0, 4, 21), np.linspace(-2, 3, 21))
slope = t - y                        # f(t, y) for y' = t - y
norm = np.sqrt(1 + slope**2)         # make every arrow the same length
plt.quiver(t, y, 1 / norm, slope / norm, angles="xy", color="gray")

tt = np.linspace(0, 4, 200)
for C in [-2, 0, 1, 3]:
    plt.plot(tt, tt - 1 + C * np.exp(-tt))   # exact solutions (Section 7)
plt.xlabel("t"); plt.ylabel("y")
plt.show()
```

The trick is in the `quiver` arguments: each arrow points in the direction $(1, f)$, scaled to unit length so steep slopes don't produce giant arrows. If you'd rather not write code, Desmos and GeoGebra can both draw slope fields in a browser; search for "slope field" in either.

> **Try It Yourself (5 mins):** Sketch (by hand, then in Python) the slope field for $y' = y(1 - y)$ on $0 \le t \le 5$, $-0.5 \le y \le 1.5$. Which horizontal lines are solutions? Where do solutions starting at $y(0) = 0.1$ and $y(0) = 1.4$ end up?

---

### 5. Setting Up Your Differential Equations Lab

Every idea in this guide comes with a few lines of Python you can run. The toolkit is the same one engineers and scientists actually use:

| Library | What it does here |
| :--- | :--- |
| **NumPy** | arrays, linear algebra, eigenvalues |
| **SciPy** | `solve_ivp` for numerical ODE solving, `scipy.signal` for transfer functions |
| **SymPy** | symbolic math: `dsolve` solves ODEs exactly, `laplace_transform` does Laplace |
| **Matplotlib** | plots |

#### Install once

If you don't have a terminal habit yet, the Pro Enough New User's Guide to Linux covers the basics (the same commands work in macOS Terminal and Windows PowerShell). The quickest clean setup uses **uv**, a fast Python package and project manager:

```bash
# macOS / Linux (Windows: see docs.astral.sh/uv for the PowerShell one-liner)
curl -LsSf https://astral.sh/uv/install.sh | sh

# Run any script with the four libraries, no virtual-env fuss
uv run --with numpy --with scipy --with sympy --with matplotlib python my_script.py
```

Prefer notebooks? `uv run --with jupyterlab --with numpy --with scipy --with sympy --with matplotlib jupyter lab` opens one in your browser. Plain `pip install numpy scipy sympy matplotlib` in a virtual environment works too.

#### Your first symbolic solve

SymPy's `dsolve` knows the textbook methods from Part 2 and Part 4. Here it solves the IVP from Section 3 and the slope-field equation from Section 4:

```python
import sympy as sp

t = sp.symbols("t")
y = sp.Function("y")

# y'' + 9y = 0 with y(0) = 1, y'(0) = 0
ode = sp.Eq(y(t).diff(t, 2) + 9 * y(t), 0)
sol = sp.dsolve(ode, ics={y(0): 1, y(t).diff(t).subs(t, 0): 0})
print(sol)

# y' = t - y, general solution
print(sp.dsolve(sp.Eq(y(t).diff(t), t - y(t))))

# Always check: substitute back in (returns (True, 0) when it works)
print(sp.checkodesol(ode, sol))
```

Output:

```text
Eq(y(t), cos(3*t))
Eq(y(t), C1*exp(-t) + t - 1)
(True, 0)
```

`C1` is SymPy's name for the arbitrary constant. `checkodesol` is the automated version of "plug it back in" from Section 2. Use it.

For quick checks without code, **Wolfram Alpha** accepts input like `solve y' = t - y, y(0) = 0`, and **Desmos** or **GeoGebra** let you slide a parameter and watch a solution move. Use them to check your work, not replace it: solving by hand teaches you what kind of answer to expect, so you notice when a computer gives you something strange.

> **Try It Yourself (5 mins):** Install the toolkit and run the SymPy example. Then ask `dsolve` for the general solution of $y' = y(1 - y)$ and compare it with your slope-field sketch from Section 4. (SymPy's form may look odd; try `sp.simplify` on it.)

---

## Part 2: First-Order Equations

### 6. Separable Equations: Sort the Variables and Integrate

Some equations come apart cleanly: everything with $y$ on one side, everything with $t$ on the other. Those are **separable** equations, and they're the first thing to check for, because when they work they're quick.

An equation is separable if you can write it as

$$
\dv{y}{t} = g(t)\,h(y).
$$

The idea is to treat $\dv{y}{t}$ like a fraction (this is legitimate; it's the chain rule in disguise), move the $y$ stuff left and the $t$ stuff right, and integrate both sides:

$$
\int \frac{dy}{h(y)} = \int g(t)\,dt.
$$

Think of it as sorting laundry: all the $y$ socks in one pile, all the $t$ shirts in the other, then deal with each pile on its own.

#### Worked example 1: exponential growth

Solve $y' = ky$, $y(0) = y_0$.

$$
\begin{aligned}
\frac{dy}{y} &= k\,dt \\
\ln\abs{y} &= kt + C \\
\abs{y} &= e^{C}e^{kt} \\
y &= Ae^{kt} \quad (A = \pm e^C, \text{ or } 0)
\end{aligned}
$$

At $t = 0$, $y = A$, so $A = y_0$ and $y = y_0e^{kt}$. This is the most important formula in the subject; Section 8 puts it to work.

#### Worked example 2: a solution that blows up

Solve $y' = t\,y^2$, $y(0) = 1$.

$$
\begin{aligned}
\int y^{-2}\,dy &= \int t\,dt \\
-\frac{1}{y} &= \frac{t^2}{2} + C
\end{aligned}
$$

At $t = 0$: $-1 = C$. So $-1/y = t^2/2 - 1$, which gives

$$
y = \frac{1}{1 - t^2/2} = \frac{2}{2 - t^2}.
$$

**Check:** $y' = \dfrac{4t}{(2 - t^2)^2}$ and $t\,y^2 = t\cdot\dfrac{4}{(2-t^2)^2}$. They match, and $y(0) = 1$. Notice the solution blows up at $t = \sqrt{2} \approx 1.414$: the nonlinear $y^2$ term feeds on itself, exactly the warning from Section 3.

#### The trap: dividing by zero

When you divided by $h(y)$, you quietly assumed $h(y) \ne 0$. Any value $y^*$ with $h(y^*) = 0$ gives a **constant solution** $y = y^*$ that the integration step loses. For $y' = ky$, that's $y = 0$ (which we rescued by allowing $A = 0$). For $y' = y(1-y)$, it's $y = 0$ and $y = 1$. Always look for these first; they turn out to be the **equilibria** that matter most in Section 10.

SymPy agrees: `sp.dsolve(sp.Eq(y(t).diff(t), t*y(t)**2), ics={y(0): 1})` returns `Eq(y(t), -2/(t**2 - 2))`, the same function rearranged.

> **Try It Yourself (6 mins):** Solve by separation: (a) $y' = y\cos t$, $y(0) = 2$; (b) $y' = -t/y$, $y(0) = 3$ (what shape is the solution curve?); (c) $\dv{v}{t} = -0.1\,v^2$, $v(0) = 20$ (a coasting boat with quadratic drag; how long until $v = 10$?). Check one answer with `dsolve`.

---

### 7. First-Order Linear Equations and the Integrating Factor

The other big family you can always solve by hand is the **first-order linear** equation:

$$
y' + p(t)\,y = q(t).
$$

It covers RC circuits, Newton cooling with a changing room temperature, mixing tanks, drug concentrations in the bloodstream, and the slope-field example $y' = t - y$ (rewrite it as $y' + y = t$).

#### The trick

The left side *almost* looks like the product rule. If we multiply the whole equation by a cleverly chosen function $\mu(t)$, we can make it *exactly* the derivative of a product:

$$
\mu y' + \mu p y = (\mu y)' \quad\text{requires}\quad \mu' = \mu p,
$$

and that's a separable equation for $\mu$, with solution

$$
\mu(t) = e^{\int p(t)\,dt}.
$$

$\mu$ is the **integrating factor**. Once you multiply by it, the equation collapses to $(\mu y)' = \mu q$, and you integrate once. The recipe:

1. Put the equation in standard form $y' + p y = q$ (coefficient of $y'$ must be 1).
2. Compute $\mu = e^{\int p\,dt}$ (skip the constant of integration; any one $\mu$ works).
3. Write $(\mu y)' = \mu q$ and integrate both sides: $\mu y = \int \mu q\,dt + C$.
4. Divide by $\mu$. Apply the initial condition.

The analogy: the integrating factor is like a currency exchange. The problem is hard in "$y$ dollars", so you convert into "$\mu y$ dollars" where the transaction is a single integral, then convert back.

#### Worked example 1: the slope-field equation

Solve $y' + y = t$, $y(0) = 0$.

Here $p = 1$, so $\mu = e^{t}$. Then $(e^{t}y)' = te^{t}$. Integrating by parts, $\int te^{t}\,dt = (t-1)e^{t} + C$. So

$$
e^{t}y = (t-1)e^{t} + C \quad\Longrightarrow\quad y = t - 1 + Ce^{-t}.
$$

With $y(0) = 0$: $0 = -1 + C$, so $C = 1$ and $y = t - 1 + e^{-t}$. That's the green curve in Figure 1.

#### Worked example 2: a pulse

Solve $y' + 2y = e^{-t}$, $y(0) = 0$.

Here $\mu = e^{2t}$, so $(e^{2t}y)' = e^{2t}e^{-t} = e^{t}$. Integrate: $e^{2t}y = e^{t} + C$, so $y = e^{-t} + Ce^{-2t}$. The initial condition gives $C = -1$:

$$
y = e^{-t} - e^{-2t}.
$$

**Check:** $y' = -e^{-t} + 2e^{-2t}$, and $y' + 2y = -e^{-t} + 2e^{-2t} + 2e^{-t} - 2e^{-2t} = e^{-t}$. Good. This shape (rise from zero, peak, decay) is exactly what a drug concentration does after a pill: absorbed at one rate, cleared at another.

#### The structure of every linear solution

Look at both answers. Each has the form

$$
y = \underbrace{Ce^{-\int p\,dt}}_{\text{homogeneous}} + \underbrace{y_p(t)}_{\text{particular}}.
$$

The **homogeneous solution** is what the system does on its own (it solves $y' + py = 0$). The **particular solution** is one specific response to the forcing $q(t)$. This split, *general = homogeneous + particular*, holds for every linear equation of any order. It's the backbone of Part 4.

#### Which first-order method?

```mermaid
flowchart TD
    A["y' = f(t, y)"] --> B{"Can you write f = g(t) h(y)?"}
    B -->|"yes"| C["Separable (Section 6)"]
    B -->|"no"| D{"Linear: y' + p(t) y = q(t)?"}
    D -->|"yes"| E["Integrating factor (Section 7)"]
    D -->|"no"| F{"Autonomous: y' = f(y)?"}
    F -->|"yes"| G["Phase line for behavior (Section 10)"]
    F -->|"no"| H["Numerical (Part 3)"]
    G --> H
```

(There are more special methods: exact equations, Bernoulli equations, substitutions. They're in every textbook and SymPy knows them all. In practice, if an equation isn't separable or linear, engineers usually go straight to numerics.)

> **Try It Yourself (6 mins):** (a) Solve $y' + 3y = 6$, $y(0) = 0$. What value does $y$ approach? (b) Solve $t\,y' + 2y = t^2$ for $t > 0$ (divide by $t$ first; $\mu = t^2$). (c) An RC circuit obeys $RC\,\dot{v} + v = V_s$. With $R = 10\ \text{k}\Omega$, $C = 100\ \mu\text{F}$, $V_s = 5\ \text{V}$ and $v(0) = 0$, find $v(t)$ and the time to reach 4 V.

---

### 8. Growth, Decay and Newton's Law of Cooling

Now the payoff. A surprising amount of the real world runs on one equation, $y' = ky$, and its close cousin $y' = k(y - y_\infty)$.

#### Exponential growth and decay

$$
y' = ky \quad\Longrightarrow\quad y = y_0e^{kt}
$$

- $k > 0$: growth (bacteria with unlimited food, money at compound interest, a chain reaction).
- $k < 0$: decay (radioactive atoms, a drug being cleared, a capacitor discharging).

Engineers rarely quote $k$ directly. They quote a time:

| Quantity | Formula | Meaning |
| :--- | :--- | :--- |
| Time constant $\tau$ | $\tau = 1/\abs{k}$ | time to fall to $1/e \approx 36.8\%$ (or grow by $e$) |
| Half-life $t_{1/2}$ | $t_{1/2} = \ln 2/\abs{k}$ | time to halve |
| Doubling time $t_2$ | $t_2 = \ln 2 / k$ | time to double |

Useful mental math: $\ln 2 \approx 0.693$, so the doubling time in years is about $70$ divided by the growth rate in percent. That's the "rule of 70" (some people use 72 because it divides evenly by more numbers).

#### Newton's law of cooling

A hot object in a room cools at a rate proportional to the temperature *difference*:

$$
\dv{T}{t} = -k\,(T - T_{\text{room}}).
$$

Substitute $u = T - T_{\text{room}}$ and it's just $u' = -ku$, so

$$
T(t) = T_{\text{room}} + (T_0 - T_{\text{room}})\,e^{-kt}.
$$

The difference decays exponentially; the temperature itself approaches the room's. (It's a model, not a law of nature: it works well when the temperature difference isn't huge and heat leaves mostly by convection. Radiation scales with $T^4$ and breaks the simple form.)

#### Worked example: when can I drink my coffee?

Coffee is poured at $90^\circ\text{C}$ in a $20^\circ\text{C}$ room. Five minutes later it's $70^\circ\text{C}$. When does it reach a drinkable $50^\circ\text{C}$?

**Step 1, find $k$** from the measurement:

$$
70 = 20 + 70e^{-5k} \;\Longrightarrow\; e^{-5k} = \tfrac{5}{7} \;\Longrightarrow\; k = \tfrac{1}{5}\ln\tfrac{7}{5} \approx 0.0673\ \text{min}^{-1}.
$$

**Step 2, solve for the time:**

$$
50 = 20 + 70e^{-kt} \;\Longrightarrow\; t = \frac{\ln(7/3)}{k} \approx \frac{0.847}{0.0673} \approx 12.6\ \text{min}.
$$

**Sanity check:** the first $20^\circ$ of cooling took 5 minutes; the next $20^\circ$ takes $7.6$ more. That makes sense: as the coffee approaches room temperature, the driving difference shrinks and cooling slows.

Here's the same calculation in Python, the way you'd do it with real measurements (more than two points, with noise):

```python
import numpy as np
from scipy.optimize import curve_fit

t_min = np.array([0, 2, 5, 8, 12, 15])
temp  = np.array([90.0, 81.0, 70.3, 60.8, 51.4, 45.4])   # thermometer readings
T_room = 20.0

model = lambda t, T0, k: T_room + (T0 - T_room) * np.exp(-k * t)
(T0, k), _ = curve_fit(model, t_min, temp, p0=[90, 0.05])
print(f"T0 = {T0:.1f} C, k = {k:.4f} per min")
print(f"time to 50 C: {np.log((T0 - T_room) / 30) / k:.1f} min")
```

Output:

```text
T0 = 90.0 C, k = 0.0671 per min
time to 50 C: 12.6 min
```

`curve_fit` finds the $T_0$ and $k$ that best match all six readings at once. That's how real parameter estimation works: you write the solution of the ODE as a model and fit it to data.

> [!TIP]
> **The 5-tau rule.** After one time constant a decaying quantity has covered about 63% of the way to its final value; after $5\tau$ it's covered over 99%. Engineers say a first-order system has "settled" after about $5\tau$. For the coffee, $\tau = 1/k \approx 15$ minutes, so it's at room temperature (for practical purposes) after a bit over an hour.

> **Try It Yourself (6 mins):** (a) A bacteria culture doubles every 20 minutes. How many times larger is it after 3 hours? Write $k$ in $\text{min}^{-1}$. (b) A body is found at 2 AM at $30^\circ\text{C}$ in a $20^\circ\text{C}$ room; an hour later it's $28^\circ\text{C}$. Assuming $37^\circ\text{C}$ at the time of death, when did it happen? (A classic forensic exercise.)

---

### 9. Mixing Tanks: Bookkeeping as a Differential Equation

Many models come not from a law of physics but from plain accounting. The rule is:

$$
\text{rate of change of stuff} = \text{rate in} - \text{rate out}.
$$

That's it. It applies to salt in a tank, pollutant in a lake, money in an account, people in a queue, drugs in a bloodstream, heat in a room. If you can draw a box and arrows for what flows in and out, you can write the ODE.

#### Worked example: brine tank

A 100-liter tank starts full of pure water. Brine containing $0.2\ \text{kg}$ of salt per liter flows in at $5\ \text{L/min}$. The tank is well stirred, and the mixture drains at $5\ \text{L/min}$. How much salt $Q(t)$ is in the tank over time?

**Rate in:** $(0.2\ \text{kg/L})(5\ \text{L/min}) = 1\ \text{kg/min}$.

**Rate out:** the outflow carries the tank's current concentration, $Q/100$ kg/L, at 5 L/min, so $\dfrac{5Q}{100} = \dfrac{Q}{20}$ kg/min.

$$
\dv{Q}{t} = 1 - \frac{Q}{20}, \qquad Q(0) = 0.
$$

**Units check:** every term is kg/min. Always do this; it catches half of all modeling errors.

This is linear (and separable). With $\mu = e^{t/20}$:

$$
\left(e^{t/20}Q\right)' = e^{t/20} \;\Longrightarrow\; e^{t/20}Q = 20e^{t/20} + C \;\Longrightarrow\; Q = 20 + Ce^{-t/20}.
$$

$Q(0) = 0$ gives $C = -20$, so

$$
Q(t) = 20\left(1 - e^{-t/20}\right)\ \text{kg}.
$$

**Interpretation:** the salt climbs toward $20$ kg, which is $100\ \text{L}\times 0.2\ \text{kg/L}$, exactly what you'd get if the tank were entirely incoming brine. The time constant is $\tau = 20$ min (tank volume divided by flow rate, a handy general result). The tank is half full of salt at $t = 20\ln 2 \approx 13.9$ min.

**Limiting-case check:** at $t = 0$ the rate of change is $1$ kg/min (only inflow, since the tank is pure). As $t \to \infty$ the rate goes to $0$ (in = out). Both make sense.

#### When the volume changes

If inflow and outflow differ, the volume changes and the coefficient stops being constant. Suppose brine enters at $6\ \text{L/min}$ and drains at $5\ \text{L/min}$. Then $V(t) = 100 + t$ and

$$
\dv{Q}{t} = 1.2 - \frac{5Q}{100 + t}.
$$

Still linear, still solvable with an integrating factor ($\mu = (100+t)^5$), just messier. This is a good place to let the computer help:

```python
import numpy as np
from scipy.integrate import solve_ivp

def tank(t, Q):
    V = 100 + t                    # liters
    return 1.2 - 5 * Q / V         # kg/min

sol = solve_ivp(tank, (0, 60), [0.0], t_eval=[0, 10, 20, 30, 60])
for t, Q in zip(sol.t, sol.y[0]):
    print(f"t = {t:4.0f} min   Q = {Q:6.2f} kg   concentration = {Q/(100+t):.3f} kg/L")
```

Output:

```text
t =    0 min   Q =   0.00 kg   concentration = 0.000 kg/L
t =   10 min   Q =   9.58 kg   concentration = 0.087 kg/L
t =   20 min   Q =  15.96 kg   concentration = 0.133 kg/L
t =   30 min   Q =  20.61 kg   concentration = 0.159 kg/L
t =   60 min   Q =  30.09 kg   concentration = 0.188 kg/L
```

We'll meet `solve_ivp` properly in Section 14. For now, sanity-check the output the way an engineer would: the concentration climbs toward the incoming $0.2$ kg/L and never passes it. Good. And the exact solution from the integrating factor, $Q = 0.2(100+t) - 0.2\cdot 100^6/(100+t)^5$, gives $30.09$ kg at $t = 60$, matching the computer to the digits shown.

> **Try It Yourself (6 mins):** A 500 L tank holds 50 kg of dissolved salt. Pure water flows in at 10 L/min and the well-mixed solution drains at 10 L/min. (a) Write the ODE and solve it. (b) When is there 5 kg left? (c) Check your answer by changing the tank code above.

---

### 10. Logistic Growth and Autonomous Equations

Exponential growth can't last. Bacteria run out of food; a new app runs out of people who haven't heard of it. The simplest fix, proposed by Pierre-François Verhulst in 1838, is to make the growth rate shrink as the population approaches a **carrying capacity** $K$:

$$
\dv{P}{t} = rP\left(1 - \frac{P}{K}\right).
$$

When $P$ is small, $1 - P/K \approx 1$ and growth is nearly exponential. When $P$ nears $K$, the factor approaches zero and growth stalls. If $P > K$, the factor is negative and the population shrinks back.

#### Equilibria and the phase line

The logistic equation is **autonomous**: $P' = f(P)$, with no $t$ on the right. For autonomous equations you can understand everything without solving.

1. **Find the equilibria:** values where $f(P) = 0$. Here $P = 0$ and $P = K$. If you start exactly there, you stay there forever.
2. **Find the sign of $f$ in between:** for $0 < P < K$, $f > 0$ (population rises). For $P > K$, $f < 0$ (falls).
3. **Draw the phase line:** a vertical line with the equilibria marked and arrows showing the direction of motion.

An equilibrium is **stable** if nearby arrows point toward it (a ball in a valley) and **unstable** if they point away (a ball on a hilltop). For the logistic equation, $K$ is stable and $0$ is unstable. A quick test: an equilibrium $P^*$ is stable if $f'(P^*) < 0$ and unstable if $f'(P^*) > 0$. Here $f'(P) = r - 2rP/K$, so $f'(0) = r > 0$ (unstable) and $f'(K) = -r < 0$ (stable).

![Logistic solution curves rising or falling to the carrying capacity, with a phase line plot of dP/dt against P beside them](figures/fig02_logistic.svg)

*Figure 2. Left: logistic solutions with $K = 1000$, $r = 0.5$ and several starting populations. Right: the phase line, $dP/dt$ plotted against $P$. Arrows show the direction of motion; $P = K$ attracts, $P = 0$ repels.*

#### The exact solution

The logistic equation is separable. Using partial fractions,

$$
\frac{1}{P(1 - P/K)} = \frac{1}{P} + \frac{1}{K - P},
$$

and after integrating and some algebra you get

$$
P(t) = \frac{K}{1 + Ae^{-rt}}, \qquad A = \frac{K - P_0}{P_0}.
$$

**Worked example.** A fish pond supports $K = 1000$ fish, the intrinsic growth rate is $r = 0.5$ per year, and you stock 100 fish. When are there 500?

$A = (1000 - 100)/100 = 9$. Set $P = 500$:

$$
500 = \frac{1000}{1 + 9e^{-0.5t}} \;\Longrightarrow\; 9e^{-0.5t} = 1 \;\Longrightarrow\; t = \frac{\ln 9}{0.5} \approx 4.39\ \text{years}.
$$

That's also the moment of fastest growth: $f(P) = rP(1 - P/K)$ is a downward parabola with its peak at $P = K/2$. Fisheries managers have long used this "harvest near half of capacity" idea (the maximum sustainable yield), though real fish stocks are messier than one ODE.

#### Harvesting: when equilibria collide

Add steady fishing at $h$ fish per year: $P' = rP(1 - P/K) - h$. As $h$ grows, the two equilibria move toward each other; at $h = rK/4$ they merge and vanish, and any more fishing collapses the population from *any* start. A sudden change in behavior as a parameter crosses a threshold is a **bifurcation**, and simple models are good at warning you where those cliff edges are.

SymPy's `dsolve` returns the same function in the form `K*P0*exp(r*t)/(K + P0*exp(r*t) - P0)`; solving for $P = 500$ gives `log(81)`, and $\ln 81 = \ln 9/0.5$. Same answer.

> **Try It Yourself (6 mins):** (a) Draw the phase line for $y' = y^2 - 4$ and classify each equilibrium. (b) For the harvested fish pond with $r = 0.5$ and $K = 1000$, what's the largest sustainable harvest $h$? (c) Use `solve_ivp` (copy the tank code pattern) to simulate the pond from $P_0 = 600$ with $h = 100$ and with $h = 130$. What happens?

---

## Part 3: Solving Anything Numerically

### 11. Euler's Method: Walking Along the Slope Field

Here's an uncomfortable truth: most differential equations you'll meet in real work have no formula for their solution. The pendulum with large swings, a rocket with changing mass and drag, a chemical reactor, a car suspension with a bump stop: all of them need a computer. The good news is that the core idea of numerical solving fits in one sentence, and you already have the picture for it.

**Stand at a point, read the slope there, take a small step in that direction, repeat.**

That's **Euler's method**: you're walking along the slope field from Section 4, one short straight segment at a time. Written out for $y' = f(t, y)$, $y(t_0) = y_0$, with step size $h$:

$$
\begin{aligned}
t_{n+1} &= t_n + h \\
y_{n+1} &= y_n + h\,f(t_n, y_n)
\end{aligned}
$$

It's the tangent-line approximation from calculus, used over and over.

#### Worked example by hand

Approximate $y(1)$ for $y' = y$, $y(0) = 1$ with $h = 0.25$. The exact answer is $e \approx 2.71828$.

| $n$ | $t_n$ | $y_n$ | slope $f = y_n$ | $y_{n+1} = y_n + 0.25\cdot f$ |
| :--- | :--- | :--- | :--- | :--- |
| 0 | 0.00 | 1.0000 | 1.0000 | 1.2500 |
| 1 | 0.25 | 1.2500 | 1.2500 | 1.5625 |
| 2 | 0.50 | 1.5625 | 1.5625 | 1.9531 |
| 3 | 0.75 | 1.9531 | 1.9531 | 2.4414 |

Euler says $y(1) \approx 2.4414$; the error is about $0.277$. Each step multiplied by $1.25$, so the answer is $1.25^4$, while the truth is $e^1$. Euler's method always undershoots here because the solution curves upward and each tangent line falls below it.

#### In code

```python
import numpy as np

def euler(f, t0, y0, h, n):
    t, y = t0, y0
    for _ in range(n):
        y = y + h * f(t, y)
        t = t + h
    return y

f = lambda t, y: y                  # y' = y, exact y = e^t
for n in [4, 10, 100, 1000]:
    h = 1 / n
    approx = euler(f, 0.0, 1.0, h, n)
    print(f"h = {h:<6} y(1) = {approx:.6f}   error = {np.e - approx:.6f}")
```

Output:

```text
h = 0.25   y(1) = 2.441406   error = 0.276876
h = 0.1    y(1) = 2.593742   error = 0.124539
h = 0.01   y(1) = 2.704814   error = 0.013468
h = 0.001  y(1) = 2.716924   error = 0.001358
```

Look at the error column: every time $h$ shrinks by 10, the error shrinks by about 10. That's what it means for Euler's method to be **first order**: global error is proportional to $h$. To get one more correct digit you need ten times as many steps. That's expensive, and it's why nobody uses plain Euler for serious work. (You might recognize $(1 + 1/n)^n \to e$ from calculus. That's Euler's method in disguise.)

> **Try It Yourself (5 mins):** By hand, take three Euler steps of $h = 0.1$ for $y' = t - y$, $y(0) = 0$. Compare with the exact $y = t - 1 + e^{-t}$ at $t = 0.3$. Then use the `euler` function to find how small $h$ must be for the error at $t = 1$ to drop below $0.001$.

---

### 12. Better Steps: Improved Euler and Runge–Kutta 4

Euler's flaw is that it uses only the slope at the *start* of each step. If the slope changes during the step, Euler doesn't notice. The fix is to sample the slope at a few points inside the step and average them cleverly. Think of a hiker who, instead of setting a compass bearing once at the trailhead, peeks ahead at the middle and end of the next stretch before committing.

#### Improved Euler (Heun's method)

Take a trial Euler step, look at the slope where you'd land, and average the two slopes:

$$
\begin{aligned}
k_1 &= f(t_n, y_n) \\
k_2 &= f(t_n + h,\; y_n + h k_1) \\
y_{n+1} &= y_n + \tfrac{h}{2}(k_1 + k_2)
\end{aligned}
$$

This is second order: halve $h$ and the error drops by about 4.

#### The classic: RK4

The fourth-order Runge–Kutta method samples four slopes (start, two at the midpoint, end) and takes a weighted average:

$$
\begin{aligned}
k_1 &= f(t_n, y_n) \\
k_2 &= f\!\left(t_n + \tfrac{h}{2},\; y_n + \tfrac{h}{2}k_1\right) \\
k_3 &= f\!\left(t_n + \tfrac{h}{2},\; y_n + \tfrac{h}{2}k_2\right) \\
k_4 &= f(t_n + h,\; y_n + h k_3) \\
y_{n+1} &= y_n + \tfrac{h}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right)
\end{aligned}
$$

If $f$ depends only on $t$, this reduces to Simpson's rule from calculus, which is a nice way to remember the 1-2-2-1 weights. RK4 is fourth order: halve $h$ and the error drops by about 16.

#### Worked example: one RK4 step by hand

For $y' = y$, $y(0) = 1$, $h = 0.5$:

$$
\begin{aligned}
k_1 &= 1 \\
k_2 &= 1 + 0.25(1) = 1.25 \\
k_3 &= 1 + 0.25(1.25) = 1.3125 \\
k_4 &= 1 + 0.5(1.3125) = 1.65625 \\
y_1 &= 1 + \tfrac{0.5}{6}(1 + 2.5 + 2.625 + 1.65625) = 1.6484375
\end{aligned}
$$

The exact value is $e^{0.5} = 1.6487213$. One RK4 step with a big step size is already right to about $3\times10^{-4}$. Euler with the same step would give $1.5$.

#### Head to head

Coding Heun and RK4 as one-step functions (just the formulas above) and running each on $y' = y$ to $t = 1$ gives:

| $h$ | Euler error | Heun error | RK4 error |
| :--- | :--- | :--- | :--- |
| 0.1 | $1.25\times10^{-1}$ | $4.20\times10^{-3}$ | $2.08\times10^{-6}$ |
| 0.05 | $6.50\times10^{-2}$ | $1.09\times10^{-3}$ | $1.36\times10^{-7}$ |

Halving $h$ cut Euler's error by about 2, Heun's by about 4, and RK4's by about 15. RK4 does four function evaluations per step to Euler's one, but at $h = 0.1$ it's 60,000 times more accurate. That trade is almost always worth it, which is why some flavor of Runge–Kutta sits inside nearly every simulation tool.

![Log-log plot of error versus step size for Euler, improved Euler and RK4 showing slopes 1, 2 and 4, and a second panel showing Euler's method oscillating and growing when the step is too large](figures/fig03_numerics.svg)

*Figure 3. Left: error at $t = 1$ for $y' = y$. On log-log axes each method is a straight line whose slope is its order. Right: Euler's method on $y' = -20y$ with a safe step (green) and a step just over the stability limit (red).*

> **Try It Yourself (5 mins):** Do one Heun step by hand for $y' = y$, $y(0) = 1$, $h = 0.5$ and compare with the RK4 and Euler results above. Then code `heun` and `rk4` step functions next to the `euler` function from Section 11 and confirm the error ratios of about 2, 4 and 16 when $h$ halves.

---

### 13. Step Size, Error and Stability

Choosing a step size looks like a pure accuracy question: smaller is better, right? Not quite. There are three separate things going on, and mixing them up is the source of most numerical grief.

#### 1. Truncation error (the method's fault)

Each step approximates a curve with something simpler, leaving a small **local error**. Over many steps these add up to the **global error**, which scales like $h^p$ for a method of order $p$ (1 for Euler, 4 for RK4). This is the error you saw shrink in the tables above.

#### 2. Round-off error (the computer's fault)

Computers keep about 16 significant digits. Make $h$ absurdly small and billions of steps each add a little round-off, so past some point shrinking $h$ makes the answer *worse*.

#### 3. Stability (the problem's fault, sort of)

This is the sneaky one. Try Euler on a fast-decaying equation:

$$
y' = -\lambda y, \qquad \lambda > 0.
$$

The exact solution $e^{-\lambda t}$ decays smoothly to zero. Euler gives $y_{n+1} = y_n - h\lambda y_n = (1 - h\lambda)\,y_n$, so

$$
y_n = (1 - h\lambda)^n\,y_0.
$$

If $\abs{1 - h\lambda} < 1$, this shrinks, as it should. But if $h\lambda > 2$, then $1 - h\lambda < -1$, and the numbers flip sign and *grow* every step. The method explodes even though the true solution is calmly decaying. For Euler the stability condition is

$$
h < \frac{2}{\lambda}.
$$

That's the red curve in Figure 3: with $\lambda = 20$ the limit is $h < 0.1$, and $h = 0.11$ oscillates and blows up.

Here's the key insight: **stability, not accuracy, can force your step size.** If your system contains a fast-decaying mode ($\lambda = 1000$, say), Euler needs $h < 0.002$ even if that mode died out long ago and you only care about something slow. RK4 has a somewhat bigger stability region (roughly $h\lambda < 2.8$ on this test equation), but the same problem. Hold that thought for Section 15.

#### Energy drift in oscillators

Euler on an undamped spring, $\ddot{x} = -x$, makes the oscillation grow a little every cycle. Game engines fix this with **semi-implicit (symplectic) Euler**: update velocity first, then position using the *new* velocity. Same cost, and energy stays bounded.

#### Adaptive step size

Real solvers don't use a fixed $h$. They estimate the local error at each step (usually by computing two answers of different orders and comparing them) and adjust: big steps where the solution is smooth, small steps where it's changing fast. You don't choose $h$; you choose a **tolerance**, and the solver picks steps to meet it. That's what `solve_ivp` does.

> [!IMPORTANT]
> **Tolerance is not accuracy.** The solver controls the error *per step*, relative (`rtol`) and absolute (`atol`). Errors can still accumulate over a long run. The honest check is to solve again with tolerances 100 times tighter and see whether the answer you care about changes. If it doesn't, you're done. If it does, keep tightening.

> **Try It Yourself (4 mins):** For $y' = -50y$, $y(0) = 1$, what's the largest stable Euler step? Run Euler from $t = 0$ to $1$ with $h = 0.03$ and $h = 0.05$ and print the last value of each. Then program semi-implicit Euler for $\ddot{x} = -x$ and compare the amplitude after 100 seconds with ordinary Euler, both with $h = 0.05$.

---

### 14. `solve_ivp`: The Engineer's Workhorse

You will almost never write your own RK4 in real work. SciPy's `solve_ivp` is a well-tested, adaptive solver with a menu of methods, and learning its handful of options covers the vast majority of ODE problems engineers face.

#### The pattern

```text
sol = solve_ivp(f, (t0, t_end), y0, method="RK45", t_eval=..., rtol=..., atol=..., events=...)
```

- `f(t, y)` returns the derivative. `y` is always a 1-D array, even for one equation.
- `(t0, t_end)` is the time span.
- `y0` is a list or array of initial values.
- `sol.t` holds the times, `sol.y` holds the solution with **one row per variable** (so `sol.y[0]` is the first variable over time). This row-per-variable layout trips everyone up once.

The default method, `RK45`, is an adaptive Runge–Kutta pair (Dormand–Prince): it computes a 4th- and 5th-order answer each step and uses the difference to pick the next step. Default tolerances are `rtol=1e-3` and `atol=1e-6`, which are loose. For anything you'll report, tighten them.

#### Higher-order equations become systems

`solve_ivp` only solves first-order systems. So you convert: for any second-order equation, introduce velocity as a new variable. The mass-spring-damper $m\ddot{x} + c\dot{x} + kx = F(t)$ becomes

$$
\begin{aligned}
\dot{x} &= v \\
\dot{v} &= \frac{F(t) - cv - kx}{m}
\end{aligned}
$$

An equation of order $n$ becomes $n$ first-order equations, always. This is also exactly the "state" idea that control engineers use (Section 37): the state is the minimum information you need, right now, to predict the future.

#### Worked example: a baseball with air drag

A ball is hit at 40 m/s, 35° above horizontal, from 1 m up. Air drag is proportional to speed squared and points against the velocity. The state is $(x, y, v_x, v_y)$:

$$
\begin{aligned}
\dot{v}_x &= -\tfrac{c}{m}\,\abs{\vb{v}}\,v_x \\
\dot{v}_y &= -g - \tfrac{c}{m}\,\abs{\vb{v}}\,v_y
\end{aligned}
$$

This has no closed-form solution. We also want the solver to stop when the ball hits the ground, which is what **events** are for.

```python
import numpy as np
from scipy.integrate import solve_ivp

g, m, c = 9.81, 0.145, 0.0009          # baseball: mass (kg); drag constant 0.5*rho*Cd*A (kg/m)

def ball(t, s):
    x, y, vx, vy = s
    v = np.hypot(vx, vy)
    return [vx, vy, -c / m * v * vx, -g - c / m * v * vy]

def hit_ground(t, s):
    return s[1]                         # height; event fires when it crosses zero
hit_ground.terminal = True              # stop the integration there
hit_ground.direction = -1               # only on the way down

v0, angle = 40.0, np.radians(35)
s0 = [0, 1.0, v0 * np.cos(angle), v0 * np.sin(angle)]
sol = solve_ivp(ball, (0, 20), s0, events=hit_ground, rtol=1e-8, atol=1e-10)

t_land = sol.t_events[0][0]
x_land = sol.y_events[0][0][0]
print(f"lands after {t_land:.2f} s, {x_land:.1f} m away ({sol.nfev} function calls)")
print(f"no-drag range would be about {v0**2 * np.sin(2*angle) / g:.1f} m")
```

Output:

```text
lands after 4.11 s, 95.6 m away (134 function calls)
no-drag range would be about 153.3 m
```

Drag cuts the range by more than a third, which is why the no-drag parabola from physics class is a starting point, not an answer. Notice how few function calls the adaptive solver needed for eight-digit accuracy.

#### Options worth knowing

| Option | What it does | When to use it |
| :--- | :--- | :--- |
| `t_eval=np.linspace(...)` | report the solution at these times | plotting, comparing with data |
| `events=fn` | find when `fn(t, y)` crosses zero | landing, threshold crossings, max height |
| `rtol`, `atol` | error tolerances | tighten for accuracy, check by tightening more |
| `max_step=...` | cap the step size | inputs with sharp, short features (bumps, pulses) |
| `method="Radau"` / `"BDF"` / `"LSODA"` | implicit or auto-switching solvers | stiff problems (next section) |

> [!CAUTION]
> **The solver can step right over a short input.** If your forcing is a 0.05-second pulse and the solver is taking 0.2-second steps because the solution was smooth, it may never "see" the pulse at all. Use `max_step`, or split the integration at the times where the input changes. Part 5 runs into exactly this with road bumps.

> **Try It Yourself (6 mins):** Add a second event to the baseball code that records the maximum height (hint: the event function is `vy`, non-terminal, with `direction = -1`). Then find the launch angle that maximizes range with drag. Is it 45°?

---

### 15. Stiff Problems: Why Your Solver Suddenly Crawls

Sooner or later you'll run a simulation that should take a second and it takes ten minutes, or the solver reports thousands of tiny steps for a solution that looks perfectly smooth. Nine times out of ten, the problem is **stiff**.

#### What stiffness is

A problem is stiff when it contains processes on wildly different time scales, and you care about the slow one. A suspension with a stiff tire (fast) and a soft spring (slow). A chemical reaction where one species reacts in microseconds and another over hours. A circuit with a tiny parasitic capacitance. The fast part settles almost instantly, but, as you saw in Section 13, an explicit method like RK45 must keep its step size below the *fast* mode's stability limit for the whole run anyway. It's like being forced to walk a marathon in baby steps because the first ten meters were icy.

#### A test problem

$$
y' = -1000\,\bigl(y - \cos t\bigr), \qquad y(0) = 0.
$$

The solution snaps to $\cos t$ within a few milliseconds (that's the $\lambda = 1000$ mode), then lazily follows $\cos t$ forever. We want it out to $t = 10$.

```python
import numpy as np
from scipy.integrate import solve_ivp

def f(t, y):
    return -1000 * (y - np.cos(t))      # fast pull toward cos(t)

for method in ["RK45", "Radau", "BDF", "LSODA"]:
    sol = solve_ivp(f, (0, 10), [0.0], method=method, rtol=1e-6, atol=1e-9)
    print(f"{method:6s} steps = {len(sol.t) - 1:5d}   f calls = {sol.nfev:6d}   "
          f"y(10) = {sol.y[0, -1]:.6f}")
```

Output:

```text
RK45   steps =  3587   f calls =  21548   y(10) = -0.839614
Radau  steps =    81   f calls =    624   y(10) = -0.839615
BDF    steps =   209   f calls =    478   y(10) = -0.839615
LSODA  steps =   255   f calls =    502   y(10) = -0.839615
```

All four get the same answer (and $\cos 10 \approx -0.839072$; the small difference is real, since $y$ lags slightly behind $\cos t$). But RK45 needed about 40 times as many function calls, and the gap grows with the stiffness ratio. On a real model with thousands of variables, that's the difference between seconds and hours.

#### The fix: implicit methods

**Implicit methods** compute the next step using the slope at the *end* of the step, which means solving an equation for $y_{n+1}$ at every step. The simplest is backward Euler:

$$
y_{n+1} = y_n + h\,f(t_{n+1}, y_{n+1}).
$$

On the test equation $y' = -\lambda y$ this gives $y_{n+1} = y_n/(1 + h\lambda)$, which shrinks for *any* positive $h$. No stability limit! Each step costs more (an equation solve, often with a Jacobian matrix), but you can take steps sized for accuracy, not stability.

SciPy's implicit choices are `Radau` (a high-order implicit Runge–Kutta method) and `BDF` (backward differentiation formulas, the workhorse of circuit and chemistry simulators). `LSODA` watches the problem and switches between an explicit and an implicit method automatically.

#### A practical rule

1. Start with the default `RK45` and tight tolerances. If it's fast, check by tightening `rtol` and you're done.
2. If the step count explodes while the solution looks smooth, suspect stiffness and switch to `method="LSODA"` or `"BDF"`.
3. If a big stiff system is still slow, give the solver a Jacobian (`jac=...`) or its sparsity pattern.

> **Try It Yourself (4 mins):** Change the 1000 in the test problem to 10 and then to 100,000. How do the RK45 and BDF step counts change? Explain the pattern in one sentence.

---

## Part 4: Oscillators, Laplace and Systems

### 16. Mass, Spring, Damper: Second-Order Equations from Newton

Almost everything that vibrates, from a guitar string to a skyscraper in the wind to the needle on an analog gauge, behaves near its resting point like one simple machine: a mass on a spring with a damper. Learn this one model deeply and you understand a huge slice of engineering.

#### The free-body diagram

Put a mass $m$ on a spring of stiffness $k$ (newtons per meter) and a damper (a "shock absorber", a piston in oil) with coefficient $c$ (newton-seconds per meter). Let $x$ be the displacement from equilibrium, positive to the right. Draw the forces on the mass:

- **Spring:** pulls back toward equilibrium, $-kx$ (Hooke's law). Stretch right, it pulls left.
- **Damper:** resists motion, $-c\dot{x}$. Moving right, it pushes left, harder the faster you go.
- **External force:** $F(t)$, whatever you push with.

Newton's second law, mass times acceleration equals the sum of forces:

$$
m\ddot{x} = -kx - c\dot{x} + F(t)
$$

or, in the standard form you'll see everywhere,

$$
m\ddot{x} + c\dot{x} + kx = F(t).
$$

It's second order (Newton's law involves acceleration), linear, and has constant coefficients. **Units check:** $m\ddot{x}$ is kg·m/s² = N, $c\dot{x}$ is (N·s/m)(m/s) = N, $kx$ is (N/m)(m) = N. Every term is a force. Good.

What about gravity on a vertical spring? Measure $x$ from the position where the spring already holds the weight (the static equilibrium), and gravity cancels out of the equation. We'll use that trick for the car in Part 5.

#### The two numbers that matter

Divide by $m$ and rename the constants:

$$
\ddot{x} + 2\zeta\omega_n\dot{x} + \omega_n^2 x = \frac{F(t)}{m}, \qquad \omega_n = \sqrt{\frac{k}{m}}, \quad \zeta = \frac{c}{2\sqrt{km}}.
$$

- $\omega_n$ (omega-n) is the **natural frequency** in radians per second: how fast the system wants to oscillate with no damping. In hertz (cycles per second) it's $f_n = \omega_n/2\pi$. Stiffer spring, faster; heavier mass, slower.
- $\zeta$ (zeta) is the **damping ratio**: a dimensionless number that says how much damping you have compared with the amount that just barely stops oscillation. $\zeta = 1$ is the dividing line.

These two numbers summarize every mass-spring-damper. A car suspension, an accelerometer and a door closer can have completely different $m$, $c$ and $k$, but if their $\zeta$ match, their motion looks the same, just faster or slower.

> [!TIP]
> **Hz versus rad/s.** Engineers quote frequencies in hertz; the math uses radians per second. The conversion is a factor of $2\pi \approx 6.28$. Mixing them up is one of the most common errors in the whole subject (Section 38). Label every frequency with its unit.

The same equation describes an RLC circuit ($L\ddot{q} + R\dot{q} + q/C = V$), a small-angle pendulum and a swaying building. Learn it once.

> **Try It Yourself (4 mins):** A 2 kg mass on a spring with $k = 200$ N/m and a damper with $c = 8$ N·s/m. Find $\omega_n$ in rad/s and Hz, and $\zeta$. What damping coefficient would make $\zeta = 1$? Then write the equation as a first-order system ready for `solve_ivp` (Section 14).

---

### 17. The Characteristic Equation: Guess an Exponential

How do you solve $m\ddot{x} + c\dot{x} + kx = 0$? Here's the trick that Euler used, and it's still the fastest way: **guess** $x = e^{rt}$ and see what $r$ has to be.

Why that guess? Because the derivatives of $e^{rt}$ are just multiples of itself ($\dot{x} = re^{rt}$, $\ddot{x} = r^2e^{rt}$), so every term in the equation is a multiple of the same function, and the equation turns into algebra:

$$
mr^2e^{rt} + cre^{rt} + ke^{rt} = 0 \quad\Longrightarrow\quad mr^2 + cr + k = 0.
$$

That quadratic is the **characteristic equation**. Its roots are

$$
r = \frac{-c \pm \sqrt{c^2 - 4mk}}{2m}.
$$

Each root gives a solution $e^{rt}$, and because the equation is linear, any combination $x = C_1e^{r_1t} + C_2e^{r_2t}$ is also a solution. That's the general solution, with two constants for two initial conditions.

#### Worked example: two real roots

Solve $\ddot{x} + 5\dot{x} + 6x = 0$, $x(0) = 1$, $\dot{x}(0) = 0$.

The characteristic equation $r^2 + 5r + 6 = (r+2)(r+3) = 0$ gives $r = -2, -3$. So

$$
x = C_1e^{-2t} + C_2e^{-3t}, \qquad \dot{x} = -2C_1e^{-2t} - 3C_2e^{-3t}.
$$

Initial conditions: $C_1 + C_2 = 1$ and $-2C_1 - 3C_2 = 0$. From the second, $C_1 = -\tfrac{3}{2}C_2$; substituting, $-\tfrac{1}{2}C_2 = 1$, so $C_2 = -2$, $C_1 = 3$:

$$
x(t) = 3e^{-2t} - 2e^{-3t}.
$$

**Check:** $x(0) = 3 - 2 = 1$ and $\dot{x}(0) = -6 + 6 = 0$. Both decaying exponentials, no oscillation.

#### Complex roots and Euler's formula

When $c^2 < 4mk$, the square root is of a negative number and the roots are complex: $r = -\alpha \pm i\omega_d$. What does $e^{(-\alpha + i\omega_d)t}$ even mean? Euler's formula says

$$
e^{i\theta} = \cos\theta + i\sin\theta,
$$

so $e^{(-\alpha \pm i\omega_d)t} = e^{-\alpha t}(\cos\omega_dt \pm i\sin\omega_dt)$. Adding and subtracting the two complex solutions gives two *real* ones, and the general real solution is

$$
x = e^{-\alpha t}\left(A\cos\omega_dt + B\sin\omega_dt\right).
$$

Read it like a sentence: an oscillation at frequency $\omega_d$ inside a decaying envelope $e^{-\alpha t}$. The real part of the root sets the decay; the imaginary part sets the wiggle. (The Pro Enough Guide to Trigonometry covers Euler's formula and phasors from the ground up.)

#### Repeated roots

If $c^2 = 4mk$ exactly, both roots equal $r = -c/2m$, and you only get one exponential. The missing second solution turns out to be $te^{rt}$, so

$$
x = (C_1 + C_2t)\,e^{rt}.
$$

The same three cases (distinct real, complex pair, repeated) cover every second-order constant-coefficient equation, and the pattern extends to higher orders: one root, one exponential.

> **Try It Yourself (5 mins):** Solve (a) $\ddot{x} - x = 0$, $x(0) = 1$, $\dot{x}(0) = 0$ (write the answer using $\cosh$); (b) $\ddot{x} + 4\dot{x} + 4x = 0$, $x(0) = 1$, $\dot{x}(0) = 0$; (c) $\ddot{x} + 4x = 0$, $x(0) = 0$, $\dot{x}(0) = 2$. Check one with `dsolve`.

---

### 18. Three Flavors of Damping

The sign of $c^2 - 4mk$ (equivalently, whether $\zeta$ is below, at or above 1) sorts every mass-spring-damper into one of three behaviors. You've felt all three.

| Case | Condition | Roots | Motion | Feels like |
| :--- | :--- | :--- | :--- | :--- |
| Underdamped | $\zeta < 1$ | complex pair | decaying oscillation | a diving board, a worn-out shock absorber |
| Critically damped | $\zeta = 1$ | repeated real | fastest return with no overshoot | a good screen-door closer |
| Overdamped | $\zeta > 1$ | two real, negative | slow creep back | a door closer full of cold honey |

![Three response curves starting at x equals 1: an underdamped decaying oscillation inside a dotted envelope, a critically damped curve that returns fastest without overshoot, and an overdamped curve that creeps slowly back](figures/fig04_damping_cases.svg)

*Figure 4. Released from $x = 1$ at rest with $\omega_n = 2$ rad/s. The dotted lines are the underdamped envelope $\pm e^{-\zeta\omega_nt}$.*

In terms of $\omega_n$ and $\zeta$, the underdamped roots are

$$
r = -\zeta\omega_n \pm i\,\omega_d, \qquad \omega_d = \omega_n\sqrt{1 - \zeta^2}.
$$

$\omega_d$ is the **damped natural frequency**, slightly lower than $\omega_n$. For light damping (say $\zeta < 0.2$) the difference is under 2%, so people often ignore it.

#### Worked example: underdamped

Solve $\ddot{x} + 2\dot{x} + 10x = 0$, $x(0) = 1$, $\dot{x}(0) = 0$.

Roots: $r = \dfrac{-2 \pm \sqrt{4 - 40}}{2} = -1 \pm 3i$. So $x = e^{-t}(A\cos 3t + B\sin 3t)$.

$x(0) = A = 1$. Differentiating, $\dot{x}(0) = -A + 3B = 0$, so $B = \tfrac{1}{3}$:

$$
x(t) = e^{-t}\left(\cos 3t + \tfrac{1}{3}\sin 3t\right).
$$

Here $\omega_n = \sqrt{10} \approx 3.16$ rad/s and $\zeta = 2/(2\sqrt{10}) \approx 0.316$. The oscillation period is $2\pi/3 \approx 2.09$ s, and the envelope shrinks by a factor of $e^{-2.09} \approx 0.12$ every cycle.

#### Measuring damping from a recording

That last number gives a practical trick. If you record a ringing system (tap a beam, bounce a car) and successive peaks are $x_1$ and $x_2$, the **logarithmic decrement** is $\delta = \ln(x_1/x_2)$, and

$$
\zeta = \frac{\delta}{\sqrt{4\pi^2 + \delta^2}}.
$$

For the example, $\delta = 2.09$ and $\zeta = 2.09/\sqrt{39.48 + 4.37} \approx 0.316$. Engineers use this to measure damping on real structures with nothing more than an accelerometer and a hammer.

#### Why critical damping isn't always the goal

Critical damping returns fastest *without overshoot*, so it sounds ideal. But many designs deliberately sit a bit below it. A slightly underdamped system ($\zeta \approx 0.6$ to $0.7$) gets close to the target faster, overshooting only a few percent, which is why analog meters and many control loops aim there. Car suspensions sit much lower, around $\zeta \approx 0.2$ to $0.4$, for reasons you'll discover in Part 5.

> **Try It Yourself (5 mins):** For $\ddot{x} + c\dot{x} + 4x = 0$, find the value of $c$ that gives critical damping. Then use `solve_ivp` to plot $x(t)$ for $c = 1, 4, 10$ from $x(0) = 1$, $\dot{x}(0) = 0$, and check which returns to within 2% of zero first.

---

### 19. Forced Oscillations and Resonance

Leave a mass-spring-damper alone and it settles down. Push it periodically and something more interesting happens: it settles into moving *at your frequency*, with an amplitude that depends dramatically on how close your frequency is to its natural one. That's resonance, and it's both an engineering hazard and an engineering tool.

#### Steady-state response

Drive the system with $F_0\cos\omega t$:

$$
m\ddot{x} + c\dot{x} + kx = F_0\cos\omega t.
$$

The solution is the homogeneous part (which decays away, the **transient**) plus a particular part that persists, the **steady state**: an oscillation at the driving frequency $\omega$ with amplitude

$$
X = \frac{F_0}{\sqrt{(k - m\omega^2)^2 + (c\omega)^2}}.
$$

(Section 20 shows how to find it.) Write it in dimensionless form with the frequency ratio $\rho = \omega/\omega_n$:

$$
\frac{Xk}{F_0} = \frac{1}{\sqrt{(1 - \rho^2)^2 + (2\zeta\rho)^2}}.
$$

$F_0/k$ is how far the force would push the spring if applied slowly, so the left side is the **amplification**: how many times bigger the motion is than the static deflection.

![Amplitude ratio versus frequency ratio for damping ratios from 0.05 to 1, showing tall sharp peaks near a ratio of 1 for light damping and flat curves for heavy damping](figures/fig05_resonance.svg)

*Figure 5. Steady-state amplitude versus driving frequency. Light damping gives a tall, narrow resonance peak near $\omega = \omega_n$.*

Three regions:

1. **Slow driving** ($\rho \ll 1$): amplitude ratio near 1. The mass just follows the force.
2. **Near resonance** ($\rho \approx 1$): the amplitude peaks. The peak value is about $1/(2\zeta)$ for light damping, so $\zeta = 0.05$ means about 10 times the static deflection. The peak sits at $\rho = \sqrt{1 - 2\zeta^2}$, just below 1.
3. **Fast driving** ($\rho \gg 1$): amplitude falls like $1/\rho^2$. The mass can't keep up and barely moves. This is how vibration isolation works.

#### The undamped case: growth without bound

With $c = 0$ and $\omega = \omega_n$ exactly, the formula divides by zero. The actual solution (Section 20's "multiply by $t$" rule) is

$$
x_p = \frac{F_0}{2m\omega_n}\,t\sin\omega_nt,
$$

an oscillation whose amplitude grows linearly forever. In reality, something always provides damping or breaks.

Resonance is useful (radio tuners, pumping a swing, quartz watches) and harmful (washing machines walking across the floor, rotating machinery passing a "critical speed", London's Millennium Bridge swaying under pedestrians in 2000 until dampers were fitted).

> [!NOTE]
> **About the Tacoma Narrows Bridge.** The 1940 collapse is often shown as a resonance example. Engineers who've studied it attribute it to aeroelastic flutter, a self-excited instability where the wind's force depends on the bridge's own motion, not to a periodic push that happened to match a natural frequency. It's a great video, but a different (and more dangerous) mechanism.

> **Try It Yourself (5 mins):** For $m = 1$, $k = 100$, $c = 2$, $F_0 = 1$: find $\omega_n$, $\zeta$, the peak amplification, and the steady amplitude at $\omega = 5$, $10$ and $20$ rad/s. Then simulate with `solve_ivp` at $\omega = 10$ from rest and watch the transient die and the steady oscillation build.

---

### 20. Undetermined Coefficients and Variation of Parameters (Lightly)

For a forced linear equation, the general solution is **homogeneous + particular** (Section 7's structure). You know how to get the homogeneous part from the characteristic equation. Here are the two standard ways to get a particular solution. In practice you'll let SymPy or Laplace transforms (next section) do this, so we'll keep it light.

#### Undetermined coefficients: make an educated guess

If the forcing is made of polynomials, exponentials, sines and cosines, the particular solution has the same shape. Guess that shape with unknown coefficients, substitute, and match terms.

| Forcing $g(t)$ | Guess for $x_p$ |
| :--- | :--- |
| constant $a$ | $A$ |
| $at + b$ | $At + B$ |
| $e^{at}$ | $Ae^{at}$ |
| $\cos\omega t$ or $\sin\omega t$ | $A\cos\omega t + B\sin\omega t$ |
| $e^{at}\cos\omega t$ | $e^{at}(A\cos\omega t + B\sin\omega t)$ |

**The resonance rule:** if your guess already solves the homogeneous equation, multiply it by $t$ (and by $t$ again if needed). That's where the $t\sin\omega_nt$ growth in Section 19 comes from.

**Worked example.** Find a particular solution of $\ddot{x} + 3\dot{x} + 2x = 4\cos t$.

Guess $x_p = A\cos t + B\sin t$. Then $\dot{x}_p = -A\sin t + B\cos t$ and $\ddot{x}_p = -A\cos t - B\sin t$. Substitute and collect:

$$
\begin{aligned}
\cos t:&\quad -A + 3B + 2A = A + 3B = 4 \\
\sin t:&\quad -B - 3A + 2B = B - 3A = 0
\end{aligned}
$$

So $B = 3A$, then $10A = 4$, giving $A = 0.4$ and $B = 1.2$:

$$
x_p = 0.4\cos t + 1.2\sin t.
$$

The homogeneous roots are $-1$ and $-2$, so the full general solution is $x = C_1e^{-t} + C_2e^{-2t} + 0.4\cos t + 1.2\sin t$. The exponentials die out, leaving an oscillation of amplitude $\sqrt{0.4^2 + 1.2^2} \approx 1.26$.

#### Variation of parameters: the general-purpose method

When the forcing isn't on the guess list (like $\sec t$), **variation of parameters** always works if you can do the integrals. With homogeneous solutions $x_1$, $x_2$ and the **Wronskian** $W = x_1\dot{x}_2 - \dot{x}_1x_2$, a particular solution of $\ddot{x} + p\dot{x} + qx = g$ is

$$
x_p = -x_1\int\frac{x_2\,g}{W}\,dt + x_2\int\frac{x_1\,g}{W}\,dt.
$$

For $\ddot{x} + x = \sec t$ this gives $x_p = \cos t\,\ln\abs{\cos t} + t\sin t$.

```python
import sympy as sp

t = sp.symbols("t")
x = sp.Function("x")
# Undetermined coefficients: x'' + 3x' + 2x = 4 cos t
print(sp.dsolve(x(t).diff(t, 2) + 3 * x(t).diff(t) + 2 * x(t) - 4 * sp.cos(t)))
# Variation of parameters: x'' + x = sec t
print(sp.dsolve(x(t).diff(t, 2) + x(t) - 1 / sp.cos(t),
                hint="nth_linear_constant_coeff_variation_of_parameters"))
```

Output:

```text
Eq(x(t), C1*exp(-2*t) + C2*exp(-t) + 6*sin(t)/5 + 2*cos(t)/5)
Eq(x(t), (C1 + t)*sin(t) + (C2 + log(cos(t)))*cos(t))
```

Both match the hand results ($6/5 = 1.2$, $2/5 = 0.4$).

> **Try It Yourself (6 mins):** Find particular solutions: (a) $\ddot{x} + 4x = 8$; (b) $\ddot{x} + \dot{x} = 2e^{t}$; (c) $\ddot{x} + 4x = \cos 2t$ (resonance: multiply your guess by $t$). Check with `dsolve`.

---

### 21. Laplace Transforms: Turning Calculus into Algebra

Engineers love the Laplace transform for one reason: it converts a linear differential equation with initial conditions into an **algebra problem**. Solve the algebra, convert back, done. It's like translating a hard sentence into a language where it's easy to say, then translating the answer back.

```mermaid
flowchart TD
    A["ODE in t (hard)"] -->|"Laplace transform"| B["Algebra in s (easy)"]
    B -->|"solve for Y(s)"| C["Y(s) = fraction"]
    C -->|"partial fractions + table"| D["y(t) (answer)"]
```

#### The definition and the key rule

The Laplace transform of a function $f(t)$, defined for $t \ge 0$, is

$$
F(s) = \mathcal{L}\{f\} = \int_0^\infty e^{-st}f(t)\,dt.
$$

You'll almost never compute that integral; you'll use a table (Appendix A has a bigger one). The reason it's magic is the derivative rule, which comes from integrating by parts:

$$
\begin{aligned}
\mathcal{L}\{y'\} &= sY(s) - y(0) \\
\mathcal{L}\{y''\} &= s^2Y(s) - s\,y(0) - y'(0)
\end{aligned}
$$

**Differentiation becomes multiplication by $s$**, and the initial conditions get folded in automatically.

| $f(t)$ | $F(s)$ |
| :--- | :--- |
| $1$ (unit step) | $1/s$ |
| $t$ | $1/s^2$ |
| $e^{at}$ | $1/(s - a)$ |
| $\sin\omega t$ | $\omega/(s^2 + \omega^2)$ |
| $\cos\omega t$ | $s/(s^2 + \omega^2)$ |
| $e^{at}\sin\omega t$ | $\omega/((s-a)^2 + \omega^2)$ |
| $\delta(t)$ (impulse) | $1$ |

#### Worked example

Solve $y'' + 3y' + 2y = 1$ (a unit step input) with $y(0) = 0$, $y'(0) = 0$.

**Transform** each term (zero initial conditions make it clean):

$$
s^2Y + 3sY + 2Y = \frac{1}{s} \quad\Longrightarrow\quad Y(s) = \frac{1}{s(s+1)(s+2)}.
$$

**Partial fractions:** write $\dfrac{1}{s(s+1)(s+2)} = \dfrac{A}{s} + \dfrac{B}{s+1} + \dfrac{C}{s+2}$. The cover-up trick gives each constant: $A = \dfrac{1}{(1)(2)} = \tfrac{1}{2}$, $B = \dfrac{1}{(-1)(1)} = -1$, $C = \dfrac{1}{(-2)(-1)} = \tfrac{1}{2}$.

**Invert** with the table:

$$
y(t) = \tfrac{1}{2} - e^{-t} + \tfrac{1}{2}e^{-2t}.
$$

**Check:** $y(0) = \tfrac{1}{2} - 1 + \tfrac{1}{2} = 0$, and as $t \to \infty$, $y \to \tfrac{1}{2}$, which is the static answer ($2y = 1$). 

```python
import sympy as sp

t, s = sp.symbols("t s", positive=True)
# Forward transform
print(sp.laplace_transform(sp.exp(-2 * t) * sp.sin(3 * t), t, s, noconds=True))
# Solve y'' + 3y' + 2y = 1, y(0) = y'(0) = 0 in the s-domain
Y = 1 / (s * (s + 1) * (s + 2))
print(sp.apart(Y, s))
print(sp.inverse_laplace_transform(Y, s, t))
```

Output:

```text
3/((s + 2)**2 + 9)
1/(2*(s + 2)) - 1/(s + 1) + 1/(2*s)
1/2 - exp(-t) + exp(-2*t)/2
```

`sp.apart` does the partial fractions for you. (SymPy may attach a `Heaviside(t)` factor to inverse transforms in some versions; it just means "for $t \ge 0$".)

Laplace handles steps, switches and impulses gracefully and leads straight to the **transfer function**. (Oliver Heaviside was solving circuit equations with operator tricks like these in the 1880s and 1890s; mathematicians later made them rigorous using Laplace's integral.)

> **Try It Yourself (6 mins):** Use Laplace transforms to solve $y' + 2y = 4$, $y(0) = 1$. Then solve $y'' + 4y = 0$, $y(0) = 2$, $y'(0) = 0$ (you'll need the initial-condition terms). Check both with SymPy.

---

### 22. Transfer Functions, Step Response and Impulse Response

Take a linear system with input $u(t)$ and output $y(t)$, start it from rest (all initial conditions zero), and Laplace-transform. For the mass-spring-damper with force input:

$$
(ms^2 + cs + k)\,Y(s) = U(s) \quad\Longrightarrow\quad G(s) = \frac{Y(s)}{U(s)} = \frac{1}{ms^2 + cs + k}.
$$

$G(s)$ is the **transfer function**: output over input, in the $s$-domain. It's a complete description of the system's linear behavior in one fraction. Different inputs, same $G$.

#### Poles tell you the behavior

The **poles** are the roots of the denominator, which are exactly the roots of the characteristic equation from Section 17. Their location in the complex plane tells you everything:

- Real part negative: the response decays (stable). The more negative, the faster.
- Real part positive: it grows (unstable).
- Imaginary part nonzero: it oscillates, at that frequency.

#### Impulse and step response

- **Impulse response:** hit the system with a sharp tap, $u = \delta(t)$ (a hammer blow with unit total impulse). Since $\mathcal{L}\{\delta\} = 1$, the output is $Y = G(s)$, so the impulse response is just the inverse transform of $G$. It's the system's fingerprint.
- **Step response:** switch on a constant input, $u = 1$ for $t \ge 0$. Then $Y = G(s)/s$. This is the standard test for anything that's supposed to track a setpoint: a thermostat, a cruise control, a car rolling up a curb.

The **final value theorem** gives the steady-state step response without inverting anything: $\lim_{t\to\infty} y(t) = \lim_{s\to 0} sY(s) = G(0)$, as long as the system is stable. For the mass-spring-damper, $G(0) = 1/k$, which is the static deflection under a unit force. Makes sense.

#### Standard second-order specs

For the standard form $G(s) = \dfrac{\omega_n^2}{s^2 + 2\zeta\omega_ns + \omega_n^2}$ (normalized so the final value is 1), the step response has well-known features:

| Spec | Formula | Meaning |
| :--- | :--- | :--- |
| Percent overshoot | $100\,e^{-\pi\zeta/\sqrt{1-\zeta^2}}$ | how far past the target it swings |
| Peak time | $\pi/\omega_d$ | when the first peak happens |
| 2% settling time | about $4/(\zeta\omega_n)$ | when it stays within 2% (rule of thumb) |

```python
import numpy as np
from scipy import signal

m, c, k = 1.0, 2.0, 10.0                       # x'' + 2x' + 10x = u(t)
G = signal.TransferFunction([1], [m, c, k])
print("poles:", G.poles)

t, y = signal.step(G, T=np.linspace(0, 10, 5001))
final = 1 / k
print(f"final value {y[-1]:.4f} (expect {final:.4f})")
print(f"peak {y.max():.4f} at t = {t[y.argmax()]:.3f} s, overshoot {100*(y.max()/final - 1):.1f}%")
outside = np.where(np.abs(y - final) > 0.02 * final)[0]
print(f"2% settling time {t[outside[-1]]:.2f} s")
```

Output:

```text
poles: [-1.+3.j -1.-3.j]
final value 0.1000 (expect 0.1000)
peak 0.1351 at t = 1.048 s, overshoot 35.1%
2% settling time 3.53 s
```

This is the system from Section 18 ($\zeta \approx 0.316$, $\omega_d = 3$). The formulas predict 35.1% overshoot and a peak at $\pi/3 \approx 1.047$ s: exact match. The rule-of-thumb settling time is $4/(0.316\cdot 3.16) = 4$ s; the true 2% time is 3.53 s. Rules of thumb are for estimates, not specs.

#### Frequency response

Plug $s = i\omega$ into $G$ and $\abs{G(i\omega)}$ is the steady-state amplitude ratio for a sine at frequency $\omega$: Figure 5 again. On log axes with phase, that's a **Bode plot** (`signal.bode(G)`).

> **Try It Yourself (5 mins):** For $G(s) = \dfrac{4}{s^2 + 2s + 4}$: find the poles, $\omega_n$, $\zeta$, predicted overshoot and peak time. Then confirm with `signal.step`. What does the impulse response look like (`signal.impulse`)?

---

### 23. Systems of ODEs and Matrix Form

Real systems have more than one moving part. Two connected tanks, a car body on its wheels, predators and prey, the four states of a baseball. Each part gets an equation, and the equations talk to each other. Write them as one **vector** equation and linear algebra does the heavy lifting.

#### Matrix form

A linear, constant-coefficient, homogeneous system looks like

$$
\dot{\vb{x}} = A\vb{x},
$$

where $\vb{x}$ is a column of state variables and $A$ is a square matrix of constants. Any linear second-order equation fits too. The mass-spring-damper with state $(x, v)$:

$$
\dv{t}\begin{pmatrix} x \\ v \end{pmatrix} = \begin{pmatrix} 0 & 1 \\ -k/m & -c/m \end{pmatrix}\begin{pmatrix} x \\ v \end{pmatrix}.
$$

#### Eigenvalues: the matrix version of guessing $e^{rt}$

For one equation we guessed $e^{rt}$. For a system, guess $\vb{x} = e^{\lambda t}\vb{v}$ for a constant vector $\vb{v}$. Substituting gives

$$
A\vb{v} = \lambda\vb{v}.
$$

A number $\lambda$ and nonzero vector $\vb{v}$ satisfying that are an **eigenvalue** and **eigenvector** of $A$: a direction that $A$ only stretches, never rotates. To find them, solve the **characteristic equation** $\det(A - \lambda I) = 0$. For a $2\times 2$ matrix that's a quadratic:

$$
\lambda^2 - (\operatorname{tr}A)\,\lambda + \det A = 0,
$$

where the **trace** $\operatorname{tr}A$ is the sum of the diagonal entries and $\det A = a_{11}a_{22} - a_{12}a_{21}$ is the **determinant**. If the eigenvalues are distinct, the general solution is

$$
\vb{x}(t) = C_1e^{\lambda_1t}\vb{v}_1 + C_2e^{\lambda_2t}\vb{v}_2.
$$

Analogy: the eigenvectors are the system's natural "lanes". Start in one lane and you stay in it, simply growing or shrinking at the rate $\lambda$. Any other start is a mix of lanes.

#### Worked example

Solve $\dot{\vb{x}} = A\vb{x}$ with $A = \begin{pmatrix} 1 & 1 \\ 4 & 1 \end{pmatrix}$ and $\vb{x}(0) = (2, 0)$.

**Eigenvalues:** $\operatorname{tr}A = 2$, $\det A = 1 - 4 = -3$, so $\lambda^2 - 2\lambda - 3 = (\lambda - 3)(\lambda + 1) = 0$: $\lambda_1 = 3$, $\lambda_2 = -1$.

**Eigenvectors:** for $\lambda = 3$, $(A - 3I)\vb{v} = 0$ gives $-2v_1 + v_2 = 0$, so $\vb{v}_1 = (1, 2)$. For $\lambda = -1$, $2v_1 + v_2 = 0$, so $\vb{v}_2 = (1, -2)$.

**Initial condition:** $C_1(1, 2) + C_2(1, -2) = (2, 0)$ gives $C_1 = C_2 = 1$:

$$
\vb{x}(t) = e^{3t}\begin{pmatrix} 1 \\ 2 \end{pmatrix} + e^{-t}\begin{pmatrix} 1 \\ -2 \end{pmatrix}.
$$

One mode grows, one decays; eventually the growing one dominates and the state heads off along $(1, 2)$.

```python
import numpy as np

A = np.array([[1.0, 1.0],
              [4.0, 1.0]])
vals, vecs = np.linalg.eig(A)
vals, vecs = np.real_if_close(vals), np.real_if_close(vecs)
print("eigenvalues:", vals)
print("eigenvectors (columns), scaled so the top entry is 1:")
print(vecs / vecs[0])
```

Output:

```text
eigenvalues: [ 3. -1.]
eigenvectors (columns), scaled so the top entry is 1:
[[ 1.  1.]
 [ 2. -2.]]
```

NumPy returns eigenvectors scaled to length 1; any nonzero multiple is equally valid, which is why we rescaled. For the mass-spring-damper matrix, $\operatorname{tr}A = -c/m$ and $\det A = k/m$, so the eigenvalue equation is $\lambda^2 + (c/m)\lambda + k/m = 0$: the characteristic equation from Section 17 again. Everything connects.

For forced systems, $\dot{\vb{x}} = A\vb{x} + B\vb{u}(t)$, the eigenvalues still decide stability. This **state-space** form is the native language of control (Section 37) and of the quarter car in Part 5.

> **Try It Yourself (6 mins):** Find the eigenvalues and eigenvectors of $\begin{pmatrix} -3 & 1 \\ 1 & -3 \end{pmatrix}$ by hand and with NumPy. Interpret: two tanks of equal size exchanging fluid, each also draining. Which eigenvector describes "both tanks draining together" and which "evening out the difference"? Which happens faster?

---

### 24. The Phase Plane: Pictures of Two-Variable Systems

For a two-variable system you can draw the state $(x_1, x_2)$ as a point in a plane and the system's equations as arrows telling that point where to go next. That plane is the **phase plane**, the curves traced by solutions are **trajectories**, and a picture of many trajectories is a **phase portrait**. It's the two-dimensional version of the slope field and the phase line, and it's how engineers and scientists *see* systems.

For the linear system $\dot{\vb{x}} = A\vb{x}$, the origin is an equilibrium, and the eigenvalues completely determine the picture:

| Eigenvalues | Name | Picture | Stable? |
| :--- | :--- | :--- | :--- |
| real, both negative | stable node | everything flows straight in | yes |
| real, both positive | unstable node | everything flows straight out | no |
| real, opposite signs | saddle | in along one eigenvector, out along the other | no |
| complex, negative real part | stable spiral | spirals in | yes |
| complex, positive real part | unstable spiral | spirals out | no |
| purely imaginary | center | closed loops forever | neutral |

![Four phase portraits: a stable node with all flow lines entering the origin, a saddle with flow in along one line and out along another, a stable spiral, and a center with closed elliptical orbits](figures/fig06_phase_portraits.svg)

*Figure 6. Phase portraits of four linear systems. The saddle is the worked example from Section 23 ($\lambda = 3, -1$); the stable spiral is a damped oscillator.*

#### The trace-determinant shortcut

Since $\lambda^2 - (\operatorname{tr}A)\lambda + \det A = 0$, you can classify without computing eigenvalues:

- $\det A < 0$: saddle.
- $\det A > 0$ and $\operatorname{tr}A < 0$: stable (node if $(\operatorname{tr}A)^2 > 4\det A$, spiral if less).
- $\det A > 0$ and $\operatorname{tr}A > 0$: unstable.
- $\operatorname{tr}A = 0$, $\det A > 0$: center.

For the mass-spring-damper, $\operatorname{tr}A = -c/m < 0$ and $\det A = k/m > 0$: always stable, a spiral when underdamped and a node when overdamped. The three damping cases from Section 18 are just regions of this chart.

To draw one, compute the arrow field on a grid and call Matplotlib's `plt.streamplot(X, Y, U, V)`, which traces flow lines through it (Figure 6 was made that way; the script is in the repo's `figures/` folder).

> **Try It Yourself (4 mins):** Classify the origin for $A = \begin{pmatrix} 0 & 1 \\ -2 & -3 \end{pmatrix}$, $\begin{pmatrix} 1 & -5 \\ 1 & -1 \end{pmatrix}$ and $\begin{pmatrix} 2 & 0 \\ 0 & 3 \end{pmatrix}$ using only the trace and determinant. Confirm with `streamplot`.

---

## Part 5: Running Scenario — Tune a Car Suspension

Time to put everything together on one realistic project. You've been handed a job: **tune the suspension of a small car** so it's comfortable on rough roads without losing grip in corners. Over the next seven sections you'll build the model, solve it by hand, hit it with bumps and wavy roads, simulate it, choose a spring and damper, and then find out what a rubber bump stop does to all your nice linear math.

### 25. The Quarter-Car Model from Free-Body Diagrams

A car has four corners, a body that can bounce, pitch and roll, and a dozen rubber bushings. The **quarter-car model** throws almost all of that away and keeps the essence: one corner of the body sitting on one wheel.

![Quarter-car schematic: a sprung mass m_s on a spring k_s and damper c_s, sitting on an unsprung wheel mass m_u, which rests on the road through a tire spring k_t; coordinates x_s, x_u and road height y point up](figures/fig07_quarter_car.svg)

*Figure 7. The quarter-car model. Each displacement is measured upward from static equilibrium.*

- **Sprung mass** $m_s$: a quarter of the body, everything above the springs.
- **Unsprung mass** $m_u$: wheel, tire, hub, brake, part of the suspension arms.
- **Suspension:** spring $k_s$ and damper (the "shock absorber") $c_s$ in parallel.
- **Tire:** modeled as a stiff spring $k_t$ (tire damping is small; we ignore it).
- **Road:** height $y(t)$ under the tire, the input.

Typical ballpark numbers for a small passenger car (real values vary a lot from car to car):

| Parameter | Symbol | Value |
| :--- | :--- | :--- |
| Sprung mass | $m_s$ | 300 kg |
| Unsprung mass | $m_u$ | 40 kg |
| Suspension spring | $k_s$ | 20,000 N/m |
| Suspension damper | $c_s$ | 1,500 N·s/m |
| Tire stiffness | $k_t$ | 200,000 N/m |

#### Free-body diagrams

Take "up" as positive. The suspension is stretched by $x_s - x_u$ and stretching at rate $\dot{x}_s - \dot{x}_u$. It pulls the body *down* and the wheel *up* with force $k_s(x_s - x_u) + c_s(\dot{x}_s - \dot{x}_u)$. The tire is compressed when the wheel moves down relative to the road, pushing the wheel up with $-k_t(x_u - y)$.

**Body:**

$$
m_s\ddot{x}_s = -k_s(x_s - x_u) - c_s(\dot{x}_s - \dot{x}_u)
$$

**Wheel:**

$$
m_u\ddot{x}_u = k_s(x_s - x_u) + c_s(\dot{x}_s - \dot{x}_u) - k_t(x_u - y)
$$

Gravity is gone because every $x$ is measured from the static position where the springs already hold the car's weight (Section 16's trick). For the record, the static sag of the suspension is $m_sg/k_s = 300 \times 9.81/20{,}000 \approx 0.15$ m. **Sign check:** if the body alone moves up ($x_s > 0$), the spring pulls it down and the wheel up. Correct.

In state-space form (Section 23) with $\vb{x} = (x_s, \dot{x}_s, x_u, \dot{x}_u)$:

$$
\dot{\vb{x}} = \begin{pmatrix} 0 & 1 & 0 & 0 \\ -\frac{k_s}{m_s} & -\frac{c_s}{m_s} & \frac{k_s}{m_s} & \frac{c_s}{m_s} \\ 0 & 0 & 0 & 1 \\ \frac{k_s}{m_u} & \frac{c_s}{m_u} & -\frac{k_s + k_t}{m_u} & -\frac{c_s}{m_u} \end{pmatrix}\vb{x} + \begin{pmatrix} 0 \\ 0 \\ 0 \\ \frac{k_t}{m_u} \end{pmatrix} y
$$

#### What we'll care about

Three outputs decide whether the suspension is good:

1. **Comfort:** body acceleration $\ddot{x}_s$. That's what your inner ear and your coffee feel.
2. **Grip (road holding):** tire load variation $k_t(x_u - y)$. A tire pressed with a steady force grips well; one whose load swings wildly (or that leaves the ground) doesn't.
3. **Rattle space:** suspension travel $x_s - x_u$. The suspension can only move so far before it hits its stops.

> **Try It Yourself (5 mins):** Redraw both free-body diagrams yourself with arrows, and derive the two equations without looking. Then check the units of each term in the wheel equation.

---

### 26. Solving the Unforced Car by Hand

Before simulating anything, get a feel for the numbers with the simplest version: treat the tire as rigid ($x_u = y = 0$). That leaves a single mass-spring-damper:

$$
300\,\ddot{x} + 1500\,\dot{x} + 20{,}000\,x = 0.
$$

$\omega_n = \sqrt{20{,}000/300} \approx 8.16$ rad/s, or $f_n \approx 1.30$ Hz. $\zeta = 1500/(2\sqrt{20{,}000\cdot 300}) \approx 0.31$: underdamped, as you'd hope for a car.

#### The bounce test

Mechanics used to check shock absorbers by pushing hard on a fender and letting go. Model that by displacing the body 5 cm, $x(0) = 0.05$ m, and releasing it from rest. (Pushing down instead just flips the sign of everything.)

Characteristic equation: $300r^2 + 1500r + 20{,}000 = 0$, so

$$
r = \frac{-1500 \pm \sqrt{1500^2 - 4(300)(20{,}000)}}{600} = -2.5 \pm 7.77i.
$$

As in Section 18, $x = e^{-2.5t}(A\cos 7.77t + B\sin 7.77t)$ with $A = 0.05$ and $-2.5A + 7.77B = 0$, so $B = 0.0161$:

$$
x(t) = 0.05\,e^{-2.5t}\left(\cos 7.77t + 0.322\sin 7.77t\right)\ \text{m}.
$$

The period is $2\pi/7.77 \approx 0.81$ s. Half a cycle later the body swings through to about $0.05\,e^{-2.5\times0.40} \approx 1.8$ cm on the other side, and each full cycle shrinks the envelope by $e^{-2.5\times 0.81} \approx 0.13$. In words: one solid rebound, a small second wiggle, done (Figure 8, left). That's what a healthy suspension feels like. A worn-out damper (say $c_s = 400$, $\zeta \approx 0.08$) would keep bouncing for several cycles.

#### Two masses, two modes

Now put the tire back. With damping removed, the system is $M\ddot{\vb{x}} + K\vb{x} = 0$ with

$$
M = \begin{pmatrix} m_s & 0 \\ 0 & m_u \end{pmatrix}, \qquad K = \begin{pmatrix} k_s & -k_s \\ -k_s & k_s + k_t \end{pmatrix}.
$$

Guessing $\vb{x} = \vb{v}\cos\omega t$ gives $K\vb{v} = \omega^2M\vb{v}$, an eigenvalue problem (Section 23). Each eigenvalue is a **natural frequency** squared, and its eigenvector is a **mode shape**:

```python
import numpy as np
from scipy.linalg import eigh

ms, mu, ks, kt = 300.0, 40.0, 20_000.0, 200_000.0
M = np.diag([ms, mu])
K = np.array([[ks, -ks],
              [-ks, ks + kt]])
w2, modes = eigh(K, M)              # solves K v = omega^2 M v
for w2_i, v in zip(w2, modes.T):
    shape = v / v[np.argmax(abs(v))]
    print(f"{np.sqrt(w2_i) / (2 * np.pi):5.2f} Hz   shape (body, wheel) = {np.round(shape, 3)}")
```

Output:

```text
 1.24 Hz   shape (body, wheel) = [1.    0.092]
11.81 Hz   shape (body, wheel) = [-0.012  1.   ]
```

- **Body bounce, 1.24 Hz:** the body moves, the wheel barely does (9% as much). A little lower than the 1.30 Hz rigid-tire estimate, because the tire adds a soft-ish spring in series.
- **Wheel hop, 11.8 Hz:** the wheel shakes between the suspension spring and the tire while the body hardly notices.

Those two frequencies, about a factor of 10 apart, organize everything that follows. Passenger-car body modes typically sit around 1 to 1.5 Hz, which is roughly the pace of walking: something our bodies tolerate well.

> **Try It Yourself (5 mins):** Redo the bounce-test hand solution with $c_s = 3000$. What's $\zeta$? How big is the first swing-through now? Then change $m_s$ to 400 kg (a loaded car) in the mode code. How do the two frequencies change?

---

### 27. Hitting a Bump: Step Input via Laplace

Suppose the road suddenly rises 5 cm and stays there, like driving up onto a raised slab. That's a step input, and Laplace transforms (Section 21) handle it beautifully.

Use the rigid-tire model again but with the road under the suspension: $m_s\ddot{x} = -k_s(x - y) - c_s(\dot{x} - \dot{y})$, so

$$
m_s\ddot{x} + c_s\dot{x} + k_sx = c_s\dot{y} + k_sy.
$$

Transform with zero initial conditions:

$$
G(s) = \frac{X(s)}{Y(s)} = \frac{c_ss + k_s}{m_ss^2 + c_ss + k_s}.
$$

Same poles as before ($-2.5 \pm 7.77i$), but now there's a **zero** in the numerator at $s = -k_s/c_s \approx -13.3$. The damper doesn't just slow the body; it also *transmits* the sudden road motion, giving the body an extra kick. With $Y(s) = 0.05/s$:

```python
import sympy as sp

t, s = sp.symbols("t s", positive=True)
ms, cs, ks = 300, 1500, 20000
H = sp.Rational(5, 100)                                # 5 cm step in the road
X = (cs * s + ks) / (ms * s**2 + cs * s + ks) * H / s  # X(s) = G(s) Y(s)
x = sp.inverse_laplace_transform(sp.apart(X, s), s, t)
print(sp.simplify(x))
print("final value:", sp.limit(s * X, s, 0))
f = sp.lambdify(t, x, "math")
ts = [i / 1000 for i in range(1, 3000)]
peak = max(ts, key=f)
print(f"peak {100 * f(peak):.2f} cm at t = {peak:.3f} s")
```

Output:

```text
(29*exp(5*t/2) + sqrt(87)*sin(5*sqrt(87)*t/6) - 29*cos(5*sqrt(87)*t/6))*exp(-5*t/2)/580
final value: 1/20
peak 7.22 cm at t = 0.324 s
```

**Read the result:**

- The final value is $0.05$ m: the body ends up 5 cm higher, riding on the raised road. The final value theorem gives this directly: $\lim_{s\to 0} sX(s) = G(0)\times 0.05 = 0.05$.
- The peak is 7.22 cm, a **44% overshoot**. A pure second-order system with $\zeta = 0.31$ would overshoot about 36% (Section 22's formula). The extra comes from the zero: the damper shoves the body up while the road is still rising.
- The ugly-looking SymPy expression is just $0.05$ plus a decaying oscillation at $5\sqrt{87}/6 \approx 7.77$ rad/s. Same frequency as the bounce test.

The full quarter car, simulated in Figure 8 (right), tells the same story with a slightly bigger peak, and shows why a soft damper is a problem: the body keeps porpoising for seconds.

![Left: the hand-solved bounce test, starting at 5 centimeters and settling within about 2 seconds. Right: full quarter-car body position after a 5 centimeter road step for three damper values; the softest overshoots most and keeps oscillating](figures/fig08_qc_responses.svg)

*Figure 8. Left: the bounce test from Section 26. Right: response to a 5 cm step for three dampers (N·s/m).*

> **Try It Yourself (5 mins):** Rerun the SymPy code with $c_s = 3000$. Does overshoot go down as much as you expected? (Remember the zero moves too.) What does that suggest about simply making the damper stiffer?

---

### 28. Wavy Roads: Sinusoidal Input and Resonance

Many roads aren't single bumps; they're waves. Concrete slabs with joints every few meters, long highway swells, gravel washboard. If the road has wavelength $\lambda$ and you drive at speed $v$, the tire sees a sinusoid at frequency

$$
f = \frac{v}{\lambda}.
$$

#### Transmissibility

Plug $s = i\omega$ into $G(s)$ (Section 22) to get the ratio of body motion to road motion at each frequency. With $\rho = \omega/\omega_n$, the magnitude is

$$
\abs{\frac{X}{Y}} = \sqrt{\frac{1 + (2\zeta\rho)^2}{(1 - \rho^2)^2 + (2\zeta\rho)^2}}.
$$

This is the **transmissibility**. At resonance with our baseline $\zeta = 0.31$ it's about 1.9: a road swell of 2 cm moves the body almost 4 cm.

![Left: transmissibility versus frequency ratio for three damping ratios; all three curves cross at the square root of 2, and above it heavier damping transmits more. Right: quarter-car body response on log axes with peaks near 1.2 and 12 hertz](figures/fig09_qc_frequency.svg)

*Figure 9. Left: rigid-tire transmissibility. Right: the full quarter car's body response, with the body peak and the wheel-hop bump.*

#### The surprise at $\sqrt{2}$

Look at the left panel: every curve passes through 1 at $\rho = \sqrt{2}$, and *above that frequency, more damping makes things worse*. Here's why. Below $\sqrt{2}\,\omega_n$ the damper's main job is to fight resonance. Above it, the body would happily stay still, and the damper is now the stiff link dragging it along with the road. That single crossing is the heart of the suspension dilemma: a damper strong enough to control the resonance makes the car harsh over small, fast bumps.

#### Worked example: highway swells

A concrete highway has slab joints that make the car pitch every 15 m. At what speed does the body resonate? Using $f_n \approx 1.24$ Hz from the two-mass model, $v = f\lambda = 1.24 \times 15 \approx 18.6$ m/s, about 67 km/h (42 mph). Drive at 110 km/h and the frequency is about 2 Hz, $\rho \approx 1.6$, past the $\sqrt{2}$ crossing: the body is isolated, but the damper now transmits.

The right panel of Figure 9 shows the full quarter car on log axes. The body peak is near 1.2 Hz; the wheel-hop mode shows up as a shoulder near 12 Hz. Between them is the isolation region where a good suspension shines. Washboard gravel, with ripples well under a meter apart, puts the input above 10 Hz at ordinary speeds, right into wheel hop, which is why those roads rattle your teeth and make the steering feel vague: the tires are bouncing.

> **Try It Yourself (5 mins):** Compute the transmissibility at $\rho = 1$ for $\zeta = 0.15$ and $\zeta = 0.5$. Then check that $\rho = \sqrt{2}$ gives exactly 1 for any $\zeta$ (substitute and simplify).

---

### 29. Simulating the Full Quarter Car with `solve_ivp`

Hand solutions gave us intuition. Now the honest model: two masses, real road shapes, all three outputs. A typical speed hump is a few meters long and several centimeters high. Model it as a smooth $\sin^2$ profile, 3.7 m long and 7.5 cm high, crossed at 8 m/s (about 29 km/h).

```python
import numpy as np
from scipy.integrate import solve_ivp

ms, mu, ks, kt, cs = 300.0, 40.0, 20_000.0, 200_000.0, 1_500.0
g = 9.81

def road(t, H=0.075, L=3.7, v=8.0):
    """Speed hump: smooth sin^2 profile, height H (m), length L (m), at speed v (m/s)."""
    T = L / v
    return H * np.sin(np.pi * t / T) ** 2 if 0 <= t <= T else 0.0

def quarter_car(t, s):
    xs, vs, xu, vu = s
    f_susp = ks * (xs - xu) + cs * (vs - vu)          # spring + damper force
    f_tire = kt * (xu - road(t))
    return [vs, -f_susp / ms, vu, (f_susp - f_tire) / mu]

t = np.linspace(0, 3, 3001)
sol = solve_ivp(quarter_car, (0, 3), [0, 0, 0, 0], t_eval=t, max_step=0.002)
xs, vs, xu, vu = sol.y
acc = np.array([quarter_car(ti, si)[1] for ti, si in zip(t, sol.y.T)])
travel = xs - xu
tire_dyn = -kt * (xu - np.array([road(ti) for ti in t]))   # change in tire load (N)
static = (ms + mu) * g

print(f"peak body acceleration   {abs(acc).max() / g:.2f} g")
print(f"max compression          {100 * -travel.min():.1f} cm")
print(f"max extension            {100 * travel.max():.1f} cm")
print(f"tire load range          {100 * (static + tire_dyn.min()) / static:.0f}% "
      f"to {100 * (static + tire_dyn.max()) / static:.0f}% of static")
```

Output:

```text
peak body acceleration   0.60 g
max compression          3.7 cm
max extension            6.6 cm
tire load range          47% to 131% of static
```

Note `max_step=0.002` (the hump lasts under half a second, and Section 14 warned that the solver can step over it) and that acceleration is recomputed from the right-hand side rather than by differentiating noisy velocity.

**Read the results.** A 0.6 g peak is a firm jolt, typical of going over a hump a bit too fast. The tire load dips to 47% of static as the wheel comes off the hump: still in contact, but with half its usual grip for a moment. If that number reached 0%, the tire would leave the ground, and the linear model (which happily lets the tire spring pull the road down) would be wrong; that's a nonlinearity we'd need to add.

> [!CAUTION]
> **Check the model before trusting the numbers.** Before using a simulation, test a case you know: set the hump height to zero (everything should stay at zero), make the hump very long and slow (the body should follow the road), and compare a step input with your Laplace result from Section 27. Ten minutes of checks beats a week of confident wrong answers.

> **Try It Yourself (6 mins):** Run the hump at 4, 8 and 16 m/s. Which speed gives the worst peak acceleration? Then find the speed where the tire load first drops to zero.

---

### 30. Comfort vs. Handling: Picking the Spring and Damper

Real roads are random roughness at every wavelength. A common simplification makes the tire's vertical *velocity* white noise (equal strength at all frequencies). Then each output's mean square is the integral over frequency of its squared frequency response times the road spectrum, computed straight from the state-space matrices.

```python
import numpy as np

ms, mu, kt = 300.0, 40.0, 200_000.0

def metrics(cs, ks):
    """RMS body acceleration and RMS tire-load change for a random road."""
    A = np.array([[0, 1, 0, 0],
                  [-ks / ms, -cs / ms, ks / ms, cs / ms],
                  [0, 0, 0, 1],
                  [ks / mu, cs / mu, -(ks + kt) / mu, -cs / mu]])
    B = np.array([0, 0, 0, kt / mu])
    f = np.linspace(0.1, 30, 6000)                 # Hz
    w = 2 * np.pi * f
    road = 1 / (1j * w)                            # random road: white-noise vertical velocity
    acc, tire = [], []
    for wi, ri in zip(w, road):
        x = np.linalg.solve(1j * wi * np.eye(4) - A, B * ri)   # steady state at this frequency
        acc.append(A[1] @ x)                       # body acceleration
        tire.append(kt * (x[2] - ri))              # tire load change
    rms = lambda h: np.sqrt(np.trapezoid(np.abs(np.array(h)) ** 2, f))
    return rms(acc), rms(tire)

a0, d0 = metrics(1500, 20_000)
print("   c_s     k_s    zeta   comfort  grip   (percent of baseline; lower is better)")
for ks in [14_000, 20_000]:
    for cs in [600, 1000, 1500, 2500, 4000]:
        a, d = metrics(cs, ks)
        zeta = cs / (2 * np.sqrt(ks * ms))
        print(f"{cs:6d} {ks:7d}   {zeta:.2f}   {100 * a / a0:6.0f}  {100 * d / d0:6.0f}")
```

Output:

```text
   c_s     k_s    zeta   comfort  grip   (percent of baseline; lower is better)
   600   14000   0.15       77     142
  1000   14000   0.24       83     114
  1500   14000   0.37       94     101
  2500   14000   0.61      116      95
  4000   14000   0.98      144     103
   600   20000   0.12       94     142
  1000   20000   0.20       93     114
  1500   20000   0.31      100     100
  2500   20000   0.51      119      95
  4000   20000   0.82      145     102
```

The numbers are percentages of the baseline (1500 N·s/m, 20,000 N/m), so lower is better in both columns.

![Trade-off curves of tire load variation against body acceleration for three spring rates as damping varies; each curve is U shaped, with soft damping comfortable but poor for grip and heavy damping harsh](figures/fig10_tradeoff.svg)

*Figure 10. Each dot is one damper setting; each color one spring. Down and left is better. The star is the baseline.*

What the sweep says:

- **Damping is a trade.** From very soft to firm, comfort first improves slightly then gets worse, while grip improves until $\zeta \approx 0.5$ and then degrades. There's no setting that wins both: comfort likes $\zeta \approx 0.2$, grip likes $\zeta \approx 0.5$.
- **A softer spring helps comfort almost for free.** Dropping $k_s$ from 20,000 to 14,000 N/m moves the whole curve left. The cost isn't in these two numbers; it's in more static sag, more travel over big single bumps (so more chance of hitting the stops), and more body roll in corners, which a quarter car can't see.
- **A stiffer spring** (red curve in Figure 10) makes things worse on both counts here.

**A reasonable pick:** $k_s = 14{,}000$ N/m with $c_s \approx 1500$ N·s/m ($\zeta \approx 0.37$) gives about 6% better comfort than baseline with grip within 1%. Then you'd check the bump-stop behavior, which is exactly what the next section does. A sporty car would choose a firmer damper; a luxury car, a softer spring with more travel.

> [!NOTE]
> **What real engineers add.** Standards like ISO 2631 weight body acceleration by frequency, because people are most sensitive to vertical vibration around 4 to 8 Hz. Real dampers are nonlinear (often softer in compression than rebound), cars have pitch and roll, and seats add another spring. The quarter car is still where every suspension design starts.

> **Try It Yourself (6 mins):** Add a rattle-space metric (RMS of $x_s - x_u$) to the `metrics` function and compare the two springs at $c_s = 1500$. Then compare their maximum compression over the 12 cm hump with the Section 31 code. Which test shows the softer spring's cost?

---

### 31. Adding a Nonlinear Bump Stop

Every suspension has a **bump stop**: a rubber or foam block that the suspension hits near the end of its travel, so a big pothole doesn't drive metal into metal. It's stiff and it only acts after a gap, which makes the model **nonlinear**: the force isn't proportional to travel any more.

$$
F_{\text{stop}} = \begin{cases} 0 & z \ge -g_0 \\ -k_{\text{stop}}\,(z + g_0) & z < -g_0 \end{cases} \qquad z = x_s - x_u
$$

(The sign makes the force push the body up when compression passes the gap $g_0$.) With a 5 cm gap and $k_{\text{stop}} = 150{,}000$ N/m, rerun bigger and bigger humps at 10 m/s:

```python
import numpy as np
from scipy.integrate import solve_ivp

ms, mu, ks, kt, cs = 300.0, 40.0, 20_000.0, 200_000.0, 1_500.0
gap, k_stop = 0.05, 150_000.0       # stop engages after 5 cm of compression

def make_car(H, use_stop, L=3.7, v=10.0):
    T = L / v
    def rhs(t, s):
        xs, vs, xu, vu = s
        y = H * np.sin(np.pi * t / T) ** 2 if 0 <= t <= T else 0.0
        z = xs - xu                                  # suspension travel (negative = compressed)
        f_susp = ks * z + cs * (vs - vu)
        if use_stop and z < -gap:
            f_susp -= k_stop * (-gap - z)            # rubber stop pushes the body up
        return [vs, -f_susp / ms, vu, (f_susp - kt * (xu - y)) / mu]
    return rhs

t = np.linspace(0, 2, 4001)
print(" hump   linear   with stop   (peak body acceleration, g)")
for H in [0.04, 0.08, 0.12]:
    row = []
    for use_stop in [False, True]:
        rhs = make_car(H, use_stop)
        sol = solve_ivp(rhs, (0, 2), [0, 0, 0, 0], t_eval=t, max_step=0.001)
        acc = [rhs(ti, si)[1] for ti, si in zip(t, sol.y.T)]
        row.append(np.max(np.abs(acc)) / 9.81)
    print(f"{100 * H:4.0f} cm  {row[0]:6.2f}   {row[1]:8.2f}")
```

Output:

```text
 hump   linear   with stop   (peak body acceleration, g)
   4 cm    0.35       0.35
   8 cm    0.70       0.70
  12 cm    1.05       1.21
```

The linear column is perfectly proportional: double the hump, double the jolt. That's **superposition** (Section 2), and everything in Parts 4 and 5 relied on it: transfer functions, transmissibility, the frequency-domain comfort metric. With the stop, small humps never reach the stop, so the two columns match; past the gap, the stop adds a sharp spike and the 12 cm hump gives 15% more acceleration than the linear model predicts.

![Left: suspension travel for a 13 centimeter hump with and without a bump stop, showing the stop limiting compression. Right: peak body acceleration against hump height, a straight line for the linear model and a line that bends upward once the bump stop engages](figures/fig11_bumpstop.svg)

*Figure 11. Left: travel for a 13 cm hump; the dashed line is where the stop engages. Right: the linear model is a straight line; the real car bends upward.*

What changes: there's no transfer function (you can linearize around an operating point, Section 32, but not across the kink) and no superposition, so no frequency-domain shortcuts. Simulation still works; just keep `max_step` small so the solver notices the instant the stop engages.

The design lesson: tune the linear spring and damper for everyday comfort and grip, then size the gap and stop stiffness so that big hits are firm but not brutal. That's how real suspensions are developed: linear analysis for the 95% case, nonlinear simulation for the edges.

> **Try It Yourself (6 mins):** Make the bump stop progressive by using $k_{\text{stop}}(z + g_0)^2$ with a new constant (choose it so the force at 2 cm into the stop matches the linear version). Does the 12 cm peak go up or down? Then try the softer 14,000 N/m spring from Section 30 with the 12 cm hump: does it hit the stop harder?

---

## Part 6: Nonlinear Worlds, PDEs and Control

### 32. Nonlinear Systems: Equilibria, Linearization and Stability

Most real systems are nonlinear, and most nonlinear systems have no formula for their solution. But there's a powerful workaround: **zoom in**. Near an equilibrium, any smooth system looks linear, just as any smooth curve looks straight under a microscope. Then everything from Sections 23 and 24 applies.

#### The recipe

For $\dot{x} = f(x, y)$, $\dot{y} = g(x, y)$:

1. **Find equilibria:** solve $f = 0$ and $g = 0$ together.
2. **Compute the Jacobian** (the matrix of partial derivatives) at each one:
$$
J = \begin{pmatrix} \pdv{f}{x} & \pdv{f}{y} \\ \pdv{g}{x} & \pdv{g}{y} \end{pmatrix}
$$
3. **Classify** with the eigenvalues, or with trace and determinant (Section 24).

The **Hartman–Grobman theorem** (engineer's version) says this works whenever no eigenvalue has zero real part: saddles, nodes and spirals of the linearization are the real picture nearby. Centers are the exception; nonlinear terms can turn them into slow spirals either way.

#### Worked example: the pendulum

A pendulum of length $L$ obeys $\ddot{\theta} + \frac{g}{L}\sin\theta = 0$. With $\omega = \dot{\theta}$ and $g/L = 1$:

$$
\dot{\theta} = \omega, \qquad \dot{\omega} = -\sin\theta.
$$

Equilibria: $\omega = 0$ and $\sin\theta = 0$, so $\theta = 0$ (hanging down) and $\theta = \pi$ (balanced upright). The Jacobian is $J = \begin{pmatrix} 0 & 1 \\ -\cos\theta & 0 \end{pmatrix}$.

- At $\theta = 0$: $\operatorname{tr}J = 0$, $\det J = 1$. A center: small swings, as in the linear $\ddot{\theta} + \theta = 0$.
- At $\theta = \pi$: $\det J = -1 < 0$. A saddle: the slightest nudge and it falls.

![Pendulum phase portrait: closed loops around the hanging equilibria, wavy lines above and below for a pendulum spinning over the top, and a red separatrix through the upright saddle points](figures/fig12_pendulum.svg)

*Figure 12. The pendulum's phase plane. Green dots: hanging (center). Red dots: upright (saddle). The red curve (the separatrix) divides swinging from spinning over the top.*

Add a little friction ($\dot{\omega} = -\sin\theta - b\omega$) and the center at $\theta = 0$ becomes a stable spiral, which matches every real pendulum. The small-angle approximation $\sin\theta \approx \theta$ is good to about 1% in period up to roughly 20° of swing.

> **Try It Yourself (5 mins):** Find and classify the equilibria of $\dot{x} = x - x^3$, $\dot{y} = -y$. Then check with `streamplot` (Section 24).

---

### 33. Populations and Epidemics: Lotka–Volterra and SIR

Two famous nonlinear models show how much you can learn from equilibria and a simulation.

#### Predator and prey

Alfred Lotka (1925) and Vito Volterra (1926) independently wrote down the model for prey $x$ (rabbits) and predators $y$ (foxes):

$$
\dot{x} = ax - bxy, \qquad \dot{y} = -cy + dxy.
$$

Rabbits grow on their own and get eaten when they meet foxes; foxes die off on their own and grow by eating. The coexistence equilibrium is $(x^*, y^*) = (c/d,\ a/b)$, and its Jacobian has $\operatorname{tr}J = 0$ and $\det J = ac > 0$: a center. Here the nonlinear model really does have closed orbits (it has a conserved quantity), so the populations cycle forever, with the predator peak lagging the prey peak (Figure 13, left). Real ecosystems are messier, but those lagged cycles do show up in data.

#### The SIR epidemic model

William Kermack and Anderson McKendrick's 1927 model splits a population of $N$ into Susceptible, Infected and Recovered:

$$
\dot{S} = -\beta\frac{SI}{N}, \qquad \dot{I} = \beta\frac{SI}{N} - \gamma I, \qquad \dot{R} = \gamma I.
$$

$\beta$ is the infection rate and $1/\gamma$ the average infectious period. The key number is the **basic reproduction number** $R_0 = \beta/\gamma$. At the start, $S \approx N$ and $\dot{I} \approx (\beta - \gamma)I$, so the outbreak grows only if $R_0 > 1$. Infections peak when $S$ falls to $N/R_0$, and the **herd immunity threshold** is $1 - 1/R_0$.

```python
import numpy as np
from scipy.integrate import solve_ivp

N, beta, gamma = 1000, 0.3, 0.1               # R0 = beta / gamma = 3

def sir(t, u):
    S, I, R = u
    new = beta * S * I / N                    # new infections per day
    return [-new, new - gamma * I, gamma * I]

sol = solve_ivp(sir, (0, 200), [999, 1, 0], t_eval=np.arange(201), rtol=1e-8)
S, I, R = sol.y
print(f"peak: {I.max():.0f} infected on day {sol.t[I.argmax()]:.0f}")
print(f"ever infected: {R[-1] + I[-1]:.0f} of {N}")
print(f"S at the peak: {S[I.argmax()]:.0f}  (theory: N / R0 = {N * gamma / beta:.0f})")
```

Output:

```text
peak: 301 infected on day 38
ever infected: 941 of 1000
S at the peak: 344  (theory: N / R0 = 333)
```

The peak arrives when $S$ is close to $N/R_0 = 333$ (the daily sampling explains the small gap). And notice that 94% end up infected, well past the 67% herd-immunity threshold: the epidemic overshoots because there are still many infected people when the threshold is crossed. That overshoot is something no linear model would show you.

![Left: Lotka-Volterra prey and predator populations cycling with the predator peaks lagging. Right: SIR curves with susceptibles falling, infections peaking, and recovered rising](figures/fig13_populations.svg)

*Figure 13. Left: predator-prey cycles. Right: an SIR epidemic with $R_0 = 3$.*

> **Try It Yourself (5 mins):** Rerun the SIR code with $\beta = 0.15$ ($R_0 = 1.5$) and with $\beta = 0.09$. How big is each epidemic? Then simulate Lotka–Volterra with $a = 1$, $b = 0.1$, $c = 1.5$, $d = 0.075$ and confirm the cycle centers on $(20, 10)$.

---

### 34. Chaos: The Lorenz System

In 1963 Edward Lorenz published a three-variable model of convection in the atmosphere:

$$
\begin{aligned}
\dot{x} &= \sigma(y - x) \\
\dot{y} &= x(\rho - z) - y \\
\dot{z} &= xy - \beta z
\end{aligned}
$$

With his parameters $\sigma = 10$, $\rho = 28$, $\beta = 8/3$, every equilibrium is unstable, yet solutions stay bounded. They wind forever around two lobes of the famous **butterfly** (the **Lorenz attractor**), never repeating and never settling.

The startling part is **sensitive dependence on initial conditions**. Run it twice from starting points $10^{-8}$ apart:

```python
import numpy as np
from scipy.integrate import solve_ivp

def lorenz(t, u, sigma=10.0, rho=28.0, beta=8 / 3):
    x, y, z = u
    return [sigma * (y - x), x * (rho - z) - y, x * y - beta * z]

t = np.linspace(0, 40, 4001)
a = solve_ivp(lorenz, (0, 40), [1.0, 1.0, 1.0], t_eval=t, rtol=1e-10, atol=1e-12)
b = solve_ivp(lorenz, (0, 40), [1.0 + 1e-8, 1.0, 1.0], t_eval=t, rtol=1e-10, atol=1e-12)
gap = np.linalg.norm(a.y - b.y, axis=0)
for T in [0, 10, 20, 30, 40]:
    print(f"t = {T:2d}   separation = {gap[T * 100]:.1e}")
```

Output:

```text
t =  0   separation = 1.0e-08
t = 10   separation = 1.8e-08
t = 20   separation = 9.3e-06
t = 30   separation = 6.6e-02
t = 40   separation = 2.0e+01
```

The gap grows roughly exponentially until it's as large as the attractor itself. By $t = 40$ the two runs have nothing to do with each other, even though the equations are completely deterministic. This is **chaos**: deterministic rules, practically unpredictable long-term behavior. Since you can never measure the initial state perfectly, there's a horizon beyond which prediction is impossible. That's the fundamental reason weather forecasts lose skill after a week or two.

![Left: the Lorenz butterfly, a trajectory looping around two lobes. Right: x versus time for two runs that start 1e-8 apart, overlapping at first and then diverging completely after about t equals 33](figures/fig14_lorenz.svg)

*Figure 14. The Lorenz attractor and two nearly identical starts that diverge.*

Two facts worth knowing. First, chaos needs at least three dimensions in a continuous autonomous system; in the plane, the **Poincaré–Bendixson theorem** says bounded trajectories can only settle to equilibria or closed loops. Second, chaotic simulations can't be "accurate" pointwise for long times; tightening tolerances only delays the divergence. What *is* reliable is the statistics and the shape of the attractor.

> **Try It Yourself (5 mins):** Change $\rho$ to 10 and rerun. Is it still chaotic? (Hint: check where the solution ends up.) Then plot `a.y[0]` against `a.y[2]` to draw the butterfly yourself.

---

### 35. A First Look at PDEs: Heat and Wave Equations

When the unknown depends on position *and* time, you get a **partial differential equation**. Two classics cover a remarkable amount of physics.

**The heat equation** describes temperature $u(x, t)$ along a rod with thermal diffusivity $\alpha$:

$$
\pdv{u}{t} = \alpha\pdv[2]{u}{x}.
$$

Read it as: a point warms up if it's colder than the average of its neighbors (positive curvature). Heat flows to smooth out bumps.

**The wave equation** describes a vibrating string with wave speed $c$:

$$
\pdv[2]{u}{t} = c^2\pdv[2]{u}{x}.
$$

Same right side, but now curvature sets the *acceleration*, so bumps travel and bounce instead of smoothing out.

#### Separation of variables

Fourier's big idea: look for solutions of the form $u = X(x)\,T(t)$. For the heat equation on a rod of length $L$ with both ends held at zero, substituting gives $T'/(\alpha T) = X''/X$. The left depends only on $t$, the right only on $x$, so both equal a constant. That splits the PDE into two ODEs you already know: $X'' = -\lambda X$ (sines that fit between the ends) and $T' = -\alpha\lambda T$ (exponential decay). Each mode is

$$
u_n = e^{-\alpha(n\pi/L)^2t}\,\sin\frac{n\pi x}{L}, \qquad n = 1, 2, 3, \dots
$$

and by superposition the solution is a sum of these, with coefficients from the Fourier sine series of the initial temperature. The key insight: **mode $n$ decays at a rate proportional to $n^2$**, so sharp wiggles vanish fast and the smooth $n = 1$ shape lingers.

**Worked example:** if $u(x, 0) = \sin\pi x + 0.5\sin 3\pi x$ on $0 \le x \le 1$, the answer is

$$
u = e^{-\alpha\pi^2t}\sin\pi x + 0.5\,e^{-9\alpha\pi^2t}\sin 3\pi x.
$$

The $n = 3$ wiggle dies nine times faster (Figure 15). For the wave equation, the same method gives standing waves $\sin(n\pi x/L)\cos(n\pi ct/L)$ that oscillate instead of decaying, at frequencies $f_n = nc/(2L)$: the harmonics of a guitar string. (The Pro Enough Guide to Quantum Mechanics meets the same mathematics in Schrödinger's equation.)

> **Try It Yourself (4 mins):** For a rod with $\alpha = 0.01$ and $L = 1$, how long until the $n = 1$ mode falls to half its initial size? How long for $n = 3$? A guitar string is 0.65 m long with wave speed 214 m/s; what is its fundamental frequency?

---

### 36. Finite Differences: Solving PDEs on a Grid

Separation of variables needs simple shapes and linear equations. For everything else, you put the PDE on a grid. Replace the second derivative with the familiar difference quotient,

$$
\pdv[2]{u}{x} \approx \frac{u_{i+1} - 2u_i + u_{i-1}}{\Delta x^2},
$$

and step forward in time with Euler. For the heat equation, each interior point updates as

$$
u_i^{\text{new}} = u_i + r\left(u_{i+1} - 2u_i + u_{i-1}\right), \qquad r = \frac{\alpha\,\Delta t}{\Delta x^2}.
$$

That's the **explicit (FTCS) scheme**, and it's a few lines of NumPy:

```python
import numpy as np

L, alpha, N = 1.0, 0.01, 51
x = np.linspace(0, L, N)
dx = x[1] - x[0]

def run(r, t_end=8.0):
    dt = r * dx**2 / alpha                     # r = alpha dt / dx^2
    u = np.sin(np.pi * x) + 0.5 * np.sin(3 * np.pi * x)
    steps = round(t_end / dt)
    for _ in range(steps):
        u[1:-1] = u[1:-1] + r * (u[2:] - 2 * u[1:-1] + u[:-2])   # ends stay at 0
    return u, steps * dt

exact = lambda t: (np.exp(-alpha * np.pi**2 * t) * np.sin(np.pi * x)
                   + 0.5 * np.exp(-9 * alpha * np.pi**2 * t) * np.sin(3 * np.pi * x))
for r in [0.4, 0.6]:
    u, t = run(r)
    print(f"r = {r}: max error at t = {t:.2f} is {np.abs(u - exact(t)).max():.1e}")
```

Output:

```text
r = 0.4: max error at t = 8.00 is 1.5e-04
r = 0.6: max error at t = 7.99 is 4.2e+31
```

With $r = 0.4$ the grid answer matches the exact solution to about $10^{-4}$ (Figure 15). With $r = 0.6$ it explodes to $10^{31}$. This is Section 13's stability limit again: the explicit heat scheme is stable only for

$$
r = \frac{\alpha\,\Delta t}{\Delta x^2} \le \frac{1}{2}.
$$

Halve $\Delta x$ for more detail and you must cut $\Delta t$ by four. That's stiffness wearing a PDE costume, and the fix is the same: implicit methods (Crank–Nicolson is the classic), or the **method of lines**, where you discretize only in space and hand the resulting big ODE system to `solve_ivp(..., method="BDF")`. For the wave equation the explicit stability rule is the **CFL condition** $c\,\Delta t/\Delta x \le 1$: information can't travel more than one grid cell per step.

![Temperature profiles along a rod at several times, smooth lines for the exact solution and dots for the finite-difference solution; the initial three-humped shape smooths into a single decaying hump](figures/fig15_heat.svg)

*Figure 15. Heat equation: exact solution (lines) and finite differences with $r = 0.4$ (dots).*

> **Try It Yourself (5 mins):** Rerun the code with $N = 101$ points and $r = 0.4$. How many time steps did it take compared with $N = 51$? Then try $r = 0.5$ and $r = 0.7$.

---

### 37. Connecting to Control: Feedback and PID

Everything so far was about predicting what a system does. **Control** is about making it do what you want. A cruise control measures speed, compares it with the target, and adjusts the throttle. The combined system, car plus controller, is just another ODE, and everything you've learned tells you whether it will behave.

```mermaid
flowchart LR
    R["Target"] --> S(("+/-"))
    S -->|"e"| C["PID"]
    C -->|"u"| P["Car"]
    P -->|"v"| M["Sensor"]
    M --> S
```

The most widely used controller in industry is **PID**:

$$
u(t) = K_pe(t) + K_i\int_0^te(\tau)\,d\tau + K_d\dot{e}(t), \qquad e = \text{target} - \text{actual}.
$$

- **P (proportional):** push harder the further you are from the target.
- **I (integral):** keep pushing as long as error has built up. Removes steady-state error.
- **D (derivative):** ease off when the error is shrinking fast. Adds damping.

Nicolas Minorsky analyzed this three-term idea for steering ships in 1922, and it still runs most thermostats, motor drives and process plants. Here's a cruise control with and without the I term:

```python
import numpy as np
from scipy.integrate import solve_ivp

m, b, target = 1000.0, 50.0, 25.0             # car mass (kg), drag (N s/m), target speed (m/s)

def cruise(t, s, Kp, Ki):
    v, integral = s
    error = target - v
    u = Kp * error + Ki * integral            # engine force from the controller (N)
    return [(u - b * v) / m, error]

for Kp, Ki in [(500, 0), (500, 50)]:
    sol = solve_ivp(cruise, (0, 120), [20.0, 0.0], args=(Kp, Ki), max_step=0.1)
    print(f"Kp = {Kp}, Ki = {Ki:3d}:  speed after 2 min = {sol.y[0, -1]:.2f} m/s")
```

Output:

```text
Kp = 500, Ki =   0:  speed after 2 min = 22.73 m/s
Kp = 500, Ki =  50:  speed after 2 min = 25.00 m/s
```

P alone settles at 22.73 m/s, short of 25. Why? In steady state, drag $bv$ must equal the controller's force $K_pe$, which needs a nonzero error: $v = K_p\cdot 25/(b + K_p) = 22.73$. The integral term keeps accumulating until the error is truly zero. Adding the integrator makes the closed loop second order, so too much $K_i$ makes it overshoot and oscillate: exactly the $\zeta$ trade-offs from Section 18, now chosen by you.

The same ideas run **active and semi-active suspensions**: sensors measure body motion and an actuator or adjustable damper pushes back, escaping the passive trade-off of Section 30. The Pro Enough Guide to Physics covers feedback and PID tuning in more depth.

> **Try It Yourself (5 mins):** Add a hill: a constant extra force of $-500$ N for $t > 60$ s. Does the PI controller recover 25 m/s? Then try $K_i = 500$. What happens to the response, and why?

---

### 38. My Answer Is Wrong, Now What?

Every engineer gets wrong answers. The pros just catch them faster. Here's the playbook, roughly in the order to try it.

```mermaid
flowchart TD
    A["Suspicious answer"] --> B["1. Units consistent in every term?"]
    B --> C["2. Plug it back in: ODE and initial conditions"]
    C --> D["3. Limits: t = 0, t to infinity, no damping"]
    D --> E["4. Hand vs numeric (or two tolerances) agree?"]
    E --> F["5. Sanity estimate of the size"]
    F --> G["Probably right"]
```

| Symptom | Likely cause | Check |
| :--- | :--- | :--- |
| Solution grows when it should decay | sign error in a restoring force or damping | free-body diagram: does the force oppose the displacement? |
| Frequency off by about 6.28 | Hz vs rad/s mix-up | $\omega = 2\pi f$; label every frequency |
| Answer off by a factor of 1000 | units (g vs kg, mm vs m, ms vs s) | carry units through one line of the equation |
| Oscillation where none is expected | arithmetic in the discriminant | recompute $c^2 - 4mk$ |
| `dsolve` answer looks different from yours | equivalent forms | `checkodesol`, or plot both |
| Laplace answer wrong by a constant | dropped an initial-condition term | $\mathcal{L}\{y''\} = s^2Y - sy(0) - y'(0)$ |
| Partial fractions don't recombine | cover-up applied to a repeated or complex factor | use `sp.apart` |
| Numeric solution oscillates and explodes | step too big for stability | smaller step, or an implicit method |
| `solve_ivp` crawls | stiff problem | `method="BDF"` or `"LSODA"` |
| Input pulse has no effect | solver stepped over it | `max_step`, or split the integration |
| Plot shows the wrong variable | `sol.y` is one row per variable | `sol.y[0]` is the first state |
| Trig values look random | degrees given to `np.sin` | NumPy uses radians |
| Model fits until a large input | hidden nonlinearity (bump stop, saturation, tire lift-off) | check the model's assumptions at extremes |

#### Five habits that catch most errors

1. **Units on every term.** If two terms in a sum have different units, the equation is wrong, full stop.
2. **Plug it back in.** By hand or with `checkodesol`. Takes a minute, catches most algebra slips.
3. **Limiting cases.** What should happen at $t = 0$? As $t \to \infty$? With no damping? With a huge mass? If the answer disagrees, find out why.
4. **Two methods.** Hand solution vs. `solve_ivp`, or `solve_ivp` at two tolerances. Agreement is evidence; disagreement is information.
5. **Sanity estimate.** Before solving, guess the size of the answer. A car body moving 3 m over a 5 cm bump, or coffee cooling below room temperature, means stop and look.

> **Try It Yourself (5 mins):** Each of these has a bug. Find it. (a) $\omega_n = \sqrt{k/m} = \sqrt{20{,}000/300} = 8.16$ Hz. (b) For $m\ddot{x} = kx - c\dot{x}$, the solution grows exponentially, so the spring is too weak. (c) The coffee model gives $T(60) = 15^\circ\text{C}$ in a $20^\circ\text{C}$ room.

---

## Appendix A: The "Pro Enough" Differential Equations Cheat Sheet

Grouped by job. The section number tells you where the full story lives.

### Classify and Check
| You want to | Do this | Section |
| :--- | :--- | :--- |
| Find the order | highest derivative present | 2 |
| Test linearity | $y$, $y'$, ... to the first power, not multiplied, not inside functions | 2 |
| Check a solution | substitute it; `sp.checkodesol(ode, sol)` | 2, 5 |
| Existence and uniqueness | $f$ and $\partial f/\partial y$ continuous near the start | 3 |

### First-Order Equations
| Form | Method | Result |
| :--- | :--- | :--- |
| $y' = g(t)h(y)$ | separate, integrate | $\int dy/h = \int g\,dt$; don't lose $h(y^*) = 0$ |
| $y' + p y = q$ | integrating factor $\mu = e^{\int p\,dt}$ | $(\mu y)' = \mu q$ |
| $y' = ky$ | exponential | $y = y_0e^{kt}$; $t_{1/2} = \ln 2/\abs{k}$, $\tau = 1/\abs{k}$ |
| $T' = -k(T - T_r)$ | Newton cooling | $T = T_r + (T_0 - T_r)e^{-kt}$ |
| $P' = rP(1 - P/K)$ | logistic | $P = K/(1 + Ae^{-rt})$, $A = (K - P_0)/P_0$ |
| $y' = f(y)$ | phase line | equilibrium stable if $f'(y^*) < 0$ |
| tank | rate in minus rate out | check every term's units |

### Second-Order Constant Coefficients: $m\ddot{x} + c\dot{x} + kx = F(t)$
| Quantity | Formula |
| :--- | :--- |
| Natural frequency | $\omega_n = \sqrt{k/m}$ rad/s, $f_n = \omega_n/2\pi$ Hz |
| Damping ratio | $\zeta = c/(2\sqrt{km})$ |
| Damped frequency | $\omega_d = \omega_n\sqrt{1 - \zeta^2}$ |
| Characteristic equation | $mr^2 + cr + k = 0$ |
| Distinct real roots | $x = C_1e^{r_1t} + C_2e^{r_2t}$ (overdamped) |
| Repeated root | $x = (C_1 + C_2t)e^{rt}$ (critical) |
| Complex roots $-\alpha \pm i\omega_d$ | $x = e^{-\alpha t}(A\cos\omega_dt + B\sin\omega_dt)$ (underdamped) |
| Log decrement | $\delta = \ln(x_1/x_2)$, $\zeta = \delta/\sqrt{4\pi^2 + \delta^2}$ |
| Forced amplitude | $X = F_0/\sqrt{(k - m\omega^2)^2 + (c\omega)^2}$ |
| Resonant peak (light damping) | about $1/(2\zeta)$ times static deflection |
| Base-excitation transmissibility | $\sqrt{(1 + (2\zeta\rho)^2)/((1 - \rho^2)^2 + (2\zeta\rho)^2)}$, equals 1 at $\rho = \sqrt{2}$ |
| Step overshoot | $100\,e^{-\pi\zeta/\sqrt{1 - \zeta^2}}$ % |
| Peak time / 2% settling | $\pi/\omega_d$ / about $4/(\zeta\omega_n)$ |
| Euler's formula | $e^{i\theta} = \cos\theta + i\sin\theta$ |

### Particular Solutions
| Forcing | Guess (multiply by $t$ if it solves the homogeneous equation) |
| :--- | :--- |
| constant / polynomial | polynomial of the same degree |
| $e^{at}$ | $Ae^{at}$ |
| $\cos\omega t$, $\sin\omega t$ | $A\cos\omega t + B\sin\omega t$ |
| anything else | variation of parameters, $W = x_1\dot{x}_2 - \dot{x}_1x_2$ |

### Laplace Transforms
| $f(t)$ | $F(s)$ | | $f(t)$ | $F(s)$ |
| :--- | :--- | :--- | :--- | :--- |
| $1$ | $1/s$ | | $\sin\omega t$ | $\omega/(s^2 + \omega^2)$ |
| $t^n$ | $n!/s^{n+1}$ | | $\cos\omega t$ | $s/(s^2 + \omega^2)$ |
| $e^{at}$ | $1/(s - a)$ | | $e^{at}\sin\omega t$ | $\omega/((s-a)^2 + \omega^2)$ |
| $te^{at}$ | $1/(s-a)^2$ | | $e^{at}\cos\omega t$ | $(s-a)/((s-a)^2 + \omega^2)$ |
| $\delta(t)$ | $1$ | | $y'$ | $sY - y(0)$ |
| $y''$ | $s^2Y - sy(0) - y'(0)$ | | final value | $\lim_{s\to0} sY(s)$ (if stable) |

Transfer function $G(s) = Y(s)/U(s)$ from rest; impulse response $= \mathcal{L}^{-1}\{G\}$; step response $= \mathcal{L}^{-1}\{G/s\}$; frequency response $\abs{G(i\omega)}$.

### Systems and Stability
| You want to | Formula |
| :--- | :--- |
| Matrix form | $\dot{\vb{x}} = A\vb{x} + B\vb{u}$ |
| Eigenvalues of $2\times2$ | $\lambda^2 - (\operatorname{tr}A)\lambda + \det A = 0$ |
| Solution (distinct $\lambda$) | $\vb{x} = C_1e^{\lambda_1t}\vb{v}_1 + C_2e^{\lambda_2t}\vb{v}_2$ |
| Classify | $\det < 0$ saddle; $\det > 0$: $\operatorname{tr} < 0$ stable, $> 0$ unstable, $= 0$ center; spiral if $\operatorname{tr}^2 < 4\det$ |
| Nonlinear equilibrium | linearize with the Jacobian $J = \partial(f, g)/\partial(x, y)$ |
| SIR | $R_0 = \beta/\gamma$; herd threshold $1 - 1/R_0$ |

### Numerical Methods
| Method | Update | Order | Notes |
| :--- | :--- | :--- | :--- |
| Euler | $y + hf(t, y)$ | 1 | stable on $y' = -\lambda y$ if $h < 2/\lambda$ |
| Improved Euler (Heun) | average of start and end slopes | 2 | |
| RK4 | $y + \tfrac{h}{6}(k_1 + 2k_2 + 2k_3 + k_4)$ | 4 | the classic |
| Backward Euler | $y + hf(t_{n+1}, y_{n+1})$ | 1 | implicit, no stability limit on decay |
| Heat FTCS | $u_i + r(u_{i+1} - 2u_i + u_{i-1})$ | | stable if $r = \alpha\Delta t/\Delta x^2 \le 1/2$ |
| Wave explicit | | | CFL: $c\Delta t/\Delta x \le 1$ |

### Python One-Liners
| Job | Code |
| :--- | :--- |
| Symbolic solve | `sp.dsolve(ode, ics={y(0): 1})` |
| Laplace / inverse | `sp.laplace_transform(f, t, s)`, `sp.inverse_laplace_transform(F, s, t)` |
| Partial fractions | `sp.apart(F, s)` |
| Numeric solve | `solve_ivp(f, (0, T), y0, rtol=1e-8, atol=1e-10)` |
| Stiff | `solve_ivp(..., method="BDF")` or `"LSODA"` |
| Stop at a crossing | `events=fn` with `fn.terminal = True` |
| Transfer function | `signal.TransferFunction(num, den)`, `signal.step(G)`, `signal.bode(G)` |
| Eigenvalues | `np.linalg.eig(A)`; `scipy.linalg.eigh(K, M)` for vibration |
| Slope field / phase portrait | `plt.quiver(...)` / `plt.streamplot(...)` |

### Greek Letters Used in This Guide
| Letter | Name | Used for |
| :--- | :--- | :--- |
| $\alpha$ | alpha | decay rate, thermal diffusivity |
| $\beta$ | beta | infection rate, Lorenz parameter |
| $\gamma$ | gamma | recovery rate |
| $\delta$ | delta | impulse $\delta(t)$, log decrement |
| $\zeta$ | zeta | damping ratio |
| $\theta$ | theta | angle |
| $\lambda$ | lambda | eigenvalue, decay rate |
| $\mu$ | mu | integrating factor |
| $\rho$ | rho | frequency ratio, Lorenz parameter |
| $\sigma$ | sigma | Lorenz parameter |
| $\tau$ | tau | time constant |
| $\omega$ | omega | angular frequency (rad/s) |

## Appendix B: The "Pro Enough" Glossary

### A
- **Adaptive step size:** a solver that changes $h$ as it goes to meet an error tolerance.
- **Amplification:** steady-state amplitude divided by the static deflection $F_0/k$.
- **Attractor:** a set that nearby trajectories approach and stay near, such as the Lorenz butterfly.
- **Autonomous equation:** an ODE with no explicit $t$ on the right side, $y' = f(y)$.

### B
- **BDF (Backward Differentiation Formula):** a family of implicit multistep methods for stiff problems.
- **Bifurcation:** a sudden change in behavior as a parameter crosses a threshold.
- **Bode plot:** frequency response magnitude and phase on log axes.
- **Boundary value problem:** conditions given at two or more places rather than one starting point.
- **Bump stop:** a stiff rubber block limiting suspension travel; a nonlinearity.

### C
- **Carrying capacity ($K$):** the population a logistic model levels off at.
- **Center:** an equilibrium surrounded by closed orbits.
- **CFL condition (Courant–Friedrichs–Lewy):** stability rule for explicit wave solvers, $c\Delta t/\Delta x \le 1$.
- **Chaos:** deterministic behavior that is unpredictable long-term because of sensitive dependence on initial conditions.
- **Characteristic equation:** the polynomial whose roots give the exponents $r$ (or eigenvalues) of a linear equation's solutions.
- **Constant-coefficient:** a linear ODE whose coefficients are numbers, not functions of $t$.
- **Crank–Nicolson:** a classic implicit, second-order scheme for the heat equation.
- **Critically damped:** $\zeta = 1$; fastest return without overshoot.
- **curve_fit:** SciPy function that fits model parameters to data by least squares.

### D
- **Damped natural frequency ($\omega_d$):** $\omega_n\sqrt{1 - \zeta^2}$; the ringing frequency of an underdamped system.
- **Damper:** a device producing force proportional to velocity, $c\dot{x}$; a shock absorber.
- **Damping ratio ($\zeta$, zeta):** $c/(2\sqrt{km})$; how damped a second-order system is.
- **Desmos / GeoGebra:** free browser graphing tools.
- **Determinant ($\det$):** for a $2\times2$ matrix, $a_{11}a_{22} - a_{12}a_{21}$.
- **Differential equation:** an equation involving an unknown function and its derivatives.
- **DOF (Degree of Freedom):** an independent coordinate; the quarter car has two (body and wheel).
- **Dormand–Prince:** the embedded 4th/5th-order Runge–Kutta pair behind `RK45`.

### E
- **Eigenvalue / eigenvector:** a number $\lambda$ and direction $\vb{v}$ with $A\vb{v} = \lambda\vb{v}$.
- **Equilibrium:** a constant solution; where all derivatives are zero.
- **Euler's formula:** $e^{i\theta} = \cos\theta + i\sin\theta$.
- **Euler's method:** step along the current slope, $y_{n+1} = y_n + hf$.
- **Event (solve_ivp):** a function whose zero crossing the solver detects and reports.
- **Existence and uniqueness theorem (Picard–Lindelöf):** conditions guaranteeing exactly one solution through a point.
- **Explicit method:** computes the next step from known values only.

### F
- **Final value theorem:** $\lim_{t\to\infty} y = \lim_{s\to0} sY(s)$ for stable systems.
- **Finite differences:** approximating derivatives with differences on a grid.
- **Free-body diagram:** a sketch of every force on one object.
- **FTCS (Forward Time, Centered Space):** the explicit heat-equation scheme.

### G
- **General solution:** the family of all solutions, with arbitrary constants.
- **Global / local error:** accumulated error over a run / error from one step.

### H
- **Half-life:** time for a decaying quantity to halve, $\ln 2/\abs{k}$.
- **Hartman–Grobman theorem:** near a hyperbolic equilibrium, a nonlinear system looks like its linearization.
- **Heat equation:** $u_t = \alpha u_{xx}$.
- **Herd immunity threshold:** fraction immune, $1 - 1/R_0$, above which an outbreak shrinks.
- **Heun's method (improved Euler):** second-order method averaging two slopes.
- **Homogeneous (linear):** right-hand side zero; no forcing.
- **Hooke's law:** spring force proportional to stretch, $-kx$.
- **Hz (hertz):** cycles per second; $f = \omega/2\pi$.

### I
- **Implicit method:** the next value appears on both sides and must be solved for; good for stiff problems.
- **Impulse ($\delta(t)$, Dirac delta):** an idealized instantaneous blow with unit total effect.
- **Impulse / step response:** a system's output for an impulse / a unit step input.
- **Initial value problem (IVP):** an ODE plus starting values.
- **Integrating factor ($\mu$, mu):** multiplier that turns $y' + py$ into $(\mu y)'$.
- **ISO 2631:** standard for evaluating human exposure to whole-body vibration.
- **Isocline / nullcline:** a curve of constant slope / of zero slope.

### J
- **Jacobian:** matrix of partial derivatives used to linearize a system.
- **Jupyter:** browser-based notebooks for running Python interactively.

### L
- **Laplace transform:** $F(s) = \int_0^\infty e^{-st}f(t)\,dt$; turns linear ODEs into algebra.
- **Linearization:** replacing a nonlinear system by its tangent linear system near a point.
- **Linear ODE:** unknown and derivatives appear only to the first power, unmultiplied.
- **Logarithmic decrement ($\delta$):** $\ln$ of the ratio of successive peaks.
- **Logistic equation:** $P' = rP(1 - P/K)$; growth with a carrying capacity $K$.
- **Lorenz system:** three-variable convection model, the classic example of chaos.
- **Lotka–Volterra:** predator-prey model.
- **LSODA:** solver that switches automatically between stiff and non-stiff methods.

### M
- **Matplotlib / NumPy / SciPy / SymPy:** Python libraries for plots / arrays / numerical methods / symbolic math.
- **Maximum sustainable yield:** the largest steady harvest, at half the carrying capacity in the logistic model.
- **Method of lines:** discretize a PDE in space only, then solve the ODE system in time.
- **Mode shape:** the pattern of motion (eigenvector) at a natural frequency.

### N
- **Natural frequency ($\omega_n$):** $\sqrt{k/m}$; the undamped oscillation rate.
- **Newton's law of cooling:** cooling rate proportional to temperature difference.
- **Node:** an equilibrium where trajectories enter or leave without spiraling.
- **Nonhomogeneous (forced):** linear ODE with nonzero right side.

### O
- **ODE (Ordinary Differential Equation):** one independent variable.
- **Order (equation):** the highest derivative present.
- **Order (method):** the power $p$ in global error $\propto h^p$.
- **Overdamped / underdamped:** $\zeta > 1$, no oscillation / $\zeta < 1$, decaying oscillation.
- **Overshoot:** how far a step response passes its final value.

### P
- **Partial fractions:** splitting a rational function into simple terms; `sp.apart`.
- **Particular solution:** any one solution of the forced equation.
- **PDE (Partial Differential Equation):** unknown depends on several variables.
- **Phase line / phase plane / phase portrait:** pictures of the state space of 1-D / 2-D autonomous systems.
- **PID (Proportional-Integral-Derivative):** the standard three-term feedback controller.
- **Poincaré–Bendixson theorem:** bounded planar trajectories approach equilibria or closed orbits, so no chaos in 2-D.
- **Pole / zero:** root of a transfer function's denominator / numerator.

### Q
- **Quarter-car model:** one body corner on one wheel; two masses, two springs, one damper.

### R
- **$R_0$ (basic reproduction number):** $\beta/\gamma$; average new infections per case early in an outbreak.
- **Radau:** an implicit Runge–Kutta method for stiff problems.
- **rad/s (radians per second):** angular frequency unit; $2\pi$ rad/s = 1 Hz.
- **Rattle space:** available suspension travel.
- **Resonance:** large response when forcing frequency is near a natural frequency.
- **RK4 / RK45:** classic 4th-order Runge–Kutta / adaptive Dormand–Prince 4(5) pair, `solve_ivp`'s default.
- **Round-off error:** error from finite floating-point precision.
- **rtol / atol:** relative and absolute error tolerances.
- **Rule of 70:** doubling time is about 70 divided by the percent growth rate.

### S
- **Saddle:** equilibrium attracting along one direction and repelling along another.
- **Semi-implicit (symplectic) Euler:** update velocity first, then position with the new velocity.
- **Separable equation:** $y' = g(t)h(y)$.
- **Separation of variables (PDE):** guessing $u = X(x)T(t)$ to split a PDE into ODEs.
- **Separatrix:** a trajectory dividing regions of different behavior.
- **Simpson's rule:** a numerical integration rule with 1-4-1 weights; RK4 reduces to it when $f$ depends only on $t$.
- **SIR model:** Susceptible-Infected-Recovered epidemic model.
- **Slope field (direction field):** short segments showing $y' = f(t, y)$ at grid points.
- **solve_ivp:** SciPy's initial value problem solver.
- **Spiral (focus):** equilibrium where trajectories wind in or out.
- **Sprung / unsprung mass:** mass above / below the suspension springs.
- **Stability (equilibrium):** nearby solutions stay near or approach it.
- **Stability (numerical):** errors don't grow from step to step.
- **State / state space:** the minimal set of variables that determines the future / the matrix form $\dot{\vb{x}} = A\vb{x} + B\vb{u}$.
- **Static deflection / static equilibrium:** how far a steady force compresses a spring / the resting position where forces balance, including gravity.
- **Steady state / transient:** the long-term response / the part that dies away.
- **Stiff problem:** mixes fast and slow time scales, forcing explicit solvers to tiny steps.
- **Superposition:** sums of solutions of a linear homogeneous equation are solutions.

### T
- **Time constant ($\tau$, tau):** $1/\abs{k}$; time to cover about 63% of a first-order change.
- **Trace ($\operatorname{tr}$):** sum of a matrix's diagonal entries.
- **Trajectory:** a solution's path in the phase plane.
- **Transfer function ($G(s)$):** output over input in the Laplace domain, from rest.
- **Transmissibility:** ratio of body motion to base (road) motion at a frequency.
- **Truncation error:** error from the method's approximation.

### U
- **Undetermined coefficients:** guess the particular solution's form and solve for constants.
- **uv:** a fast Python package and environment manager.

### V
- **Variation of parameters:** general formula for a particular solution using the Wronskian.

### W
- **Wave equation:** $u_{tt} = c^2u_{xx}$.
- **Wheel hop:** the unsprung mass bouncing between suspension and tire, around 10 to 15 Hz in cars.
- **White noise:** a random signal with equal strength at all frequencies.
- **Wolfram Alpha:** web tool that solves and checks math.
- **Wronskian ($W$):** $x_1\dot{x}_2 - \dot{x}_1x_2$; nonzero for independent solutions.

## Appendix C: Where to Learn More

### Books
- **Boyce, DiPrima and Meade, *Elementary Differential Equations and Boundary Value Problems* (Wiley):** the standard first-course textbook, with proofs and many exercises.
- **Edwards, Penney and Calvis, *Differential Equations and Boundary Value Problems: Computing and Modeling* (Pearson):** strong on modeling and computer use.
- **Blanchard, Devaney and Hall, *Differential Equations* (Cengage):** qualitative-first, lots of phase planes.
- **Gilbert Strang, *Differential Equations and Linear Algebra* (Wellesley-Cambridge):** ties ODEs to matrices the way engineers use them.
- **Tenenbaum and Pollard, *Ordinary Differential Equations* (Dover):** a huge, cheap classic full of worked problems.
- **Steven Strogatz, *Nonlinear Dynamics and Chaos* (CRC Press):** the best next step after Part 6; readable and fun.
- **V. I. Arnold, *Ordinary Differential Equations* (Springer):** geometric and rigorous, for when you want the proofs.
- **Hairer, Nørsett and Wanner, *Solving Ordinary Differential Equations I* (Springer):** the reference on numerical ODE methods.
- **Åström and Murray, *Feedback Systems* (Princeton; free PDF from the authors):** control theory from the ODE point of view.
- **Thomas Gillespie, *Fundamentals of Vehicle Dynamics* (SAE):** where suspension models like the quarter car are developed properly.
- **Steven Strogatz, *Infinite Powers* (Houghton Mifflin Harcourt):** popular history of calculus and its equations; great bedtime reading.

### Courses and Docs
- **MIT OpenCourseWare 18.03 Differential Equations:** full lectures, notes and problem sets.
- **Paul's Online Math Notes (tutorial.math.lamar.edu):** clear notes and practice problems for every hand method in Parts 2 and 4.
- **SciPy documentation for `solve_ivp` and `scipy.signal`:** the definitive option lists.
- **SymPy documentation, ODE module:** every `dsolve` hint explained.
- **Python Programming and Numerical Methods (Kong, Siauw and Bayen; free online from UC Berkeley):** numerical methods in Python, including ODEs.

### YouTube
- **3Blue1Brown, "Differential equations" series:** beautiful visual intuition for phase spaces, the heat equation and Fourier series.
- **Steve Brunton:** engineering-focused lectures on ODEs, dynamical systems and control.
- **Trefor Bazett:** a complete, friendly differential equations playlist.
- **MIT "Learn Differential Equations: Up Close with Gilbert Strang and Cleve Moler":** short videos pairing theory with numerical methods.

### Tools and Practice
- **Desmos and GeoGebra:** slope fields and sliders in the browser.
- **Wolfram Alpha:** check answers.
- **Paul's Online Math Notes practice problems and MIT 18.03 problem sets:** for drilling hand techniques, with solutions.

## Appendix D: Answers to the Try It Yourself Problems

**1.** (a) $m' = -km$. (b) $N' = kN(1000 - N)$. (c) $v' = g - kv$.

**2.** (a) 2nd order, linear, nonhomogeneous. (b) 1st, nonlinear. (c) 2nd, linear, homogeneous (variable coefficients). (d) 1st, nonlinear, autonomous. $y = t$ and $y = 1/t$ solve (c); $y = t^2$ gives $3t^2 \ne 0$.

**3.** (a) $y = 4e^{-t/2}$. (b) $y' = 1/(1-t)^2 = y^2$, $y(0) = 1$. (c) $y = 2/(1 - 2t)$ blows up at $t = 1/2$.

**4.** $y = 0$ and $y = 1$ are solutions. From 0.1 the solution rises to 1; from 1.4 it falls to 1.

**5.** SymPy returns a form equivalent to $y = 1/(1 + Ce^{-t})$.

**6.** (a) $y = 2e^{\sin t}$. (b) $y^2 + t^2 = 9$, a circle: $y = \sqrt{9 - t^2}$. (c) $1/v = 1/20 + 0.1t$; $v = 10$ at $t = 0.5$ s.

**7.** (a) $y = 2(1 - e^{-3t}) \to 2$. (b) $(t^2y)' = t^3$, so $y = t^2/4 + C/t^2$. (c) $RC = 1$ s, $v = 5(1 - e^{-t})$; 4 V at $t = \ln 5 \approx 1.61$ s.

**8.** (a) $k = \ln 2/20 \approx 0.0347\ \text{min}^{-1}$; 9 doublings, 512 times. (b) $k = \ln(10/8) \approx 0.223$ per hour; $17 = 10e^{k\Delta}$ gives $\Delta \approx 2.38$ h before 2 AM, about 11:37 PM.

**9.** (a) $Q' = -Q/50$, $Q = 50e^{-t/50}$. (b) $t = 50\ln 10 \approx 115$ min.

**10.** (a) $y = -2$ stable, $y = 2$ unstable. (b) $h = rK/4 = 125$. (c) $h = 100$: settles near 724 (equilibria 724 and 276). $h = 130$: collapses to zero.

**11.** $y_1 = 0$, $y_2 = 0.01$, $y_3 = 0.029$; exact $y(0.3) \approx 0.0408$. Error below 0.001 at $t = 1$ needs about $h \le 0.005$ (roughly 190 steps).

**12.** Heun: $k_1 = 1$, $k_2 = 1.5$, $y_1 = 1.625$ (exact 1.6487; Euler 1.5, RK4 1.6484). Error ratios about 2, 4, 15 to 16.

**13.** $h < 0.04$. $h = 0.03$ gives about $-1\times10^{-10}$ (tiny, sign-flipping); $h = 0.05$ gives about 3300. After 100 s with $h = 0.05$, ordinary Euler's amplitude grows to about 12; semi-implicit stays about 1.

**14.** Max height about 21.3 m at 35°. With drag the best angle is about 41° (range about 97 m), below 45°.

**15.** At $\lambda = 10$ both take about 180 steps (not stiff). At $\lambda = 10^5$ RK45 takes about 300,000 steps while BDF still takes about 200. Explicit step counts scale with the fastest rate; implicit ones don't.

**16.** $\omega_n = 10$ rad/s (1.59 Hz), $\zeta = 0.2$; critical $c = 40$ N·s/m. $\dot{x} = v$, $\dot{v} = (-8v - 200x)/2$.

**17.** (a) $x = \cosh t$. (b) $x = (1 + 2t)e^{-2t}$. (c) $x = \sin 2t$.

**18.** $c = 4$. It (critical) settles within 2% first, at about 2.9 s; $c = 1$ takes about 7.1 s, $c = 10$ about 9.5 s.

**19.** $\omega_n = 10$, $\zeta = 0.1$, peak amplification about 5.0. Amplitudes: 0.0132, 0.0500, 0.0033.

**20.** (a) $x_p = 2$. (b) $x_p = e^{t}$. (c) $x_p = \tfrac{t}{4}\sin 2t$.

**21.** $Y = (s + 4)/(s(s + 2))$, $y = 2 - e^{-2t}$. $Y = 2s/(s^2 + 4)$, $y = 2\cos 2t$.

**22.** Poles $-1 \pm i\sqrt{3}$; $\omega_n = 2$, $\zeta = 0.5$; overshoot about 16.3%, peak at $\pi/\sqrt{3} \approx 1.81$ s. Impulse response $\tfrac{4}{\sqrt{3}}e^{-t}\sin\sqrt{3}t$.

**23.** $\lambda = -2$ with $(1, 1)$: both tanks draining together (slower). $\lambda = -4$ with $(1, -1)$: the difference evening out (faster).

**24.** Stable node ($\operatorname{tr} = -3$, $\det = 2$, $9 > 8$); center ($\operatorname{tr} = 0$, $\det = 4$); unstable node.

**25.** Every term is in newtons.

**26.** $c_s = 3000$: $\zeta \approx 0.61$; first swing-through about 0.44 cm. At $m_s = 400$ kg the body mode drops from 1.24 to 1.07 Hz; wheel hop stays at 11.8 Hz.

**27.** Overshoot falls only from 44% to 24%: the zero moves closer to the origin ($-k_s/c_s \approx -6.7$) and adds more kick, so a stiffer damper makes the initial jolt harsher.

**28.** About 3.48 for $\zeta = 0.15$ and 1.41 for $\zeta = 0.5$. At $\rho = \sqrt{2}$ numerator and denominator are both $1 + 8\zeta^2$.

**29.** Peak acceleration about 0.30 g at 4 m/s, 0.60 g at 8, 0.79 g at 16. The tire first unloads completely at about 21 m/s (about 77 km/h).

**30.** For this random road the RMS travel is almost identical for the two springs. The cost shows up on the 12 cm hump: about 7.4 cm compression with the soft spring versus 6.9 cm (no stop), so it goes deeper into the stop.

**31.** The progressive stop ($k = 7.5\times10^{6}\ \text{N/m}^2$) gives about 1.16 g, lower than 1.21 g: gentler at first contact. With the softer spring the peak is about 1.02 g even though it goes slightly deeper into the stop.

**32.** $(0, 0)$ saddle; $(\pm1, 0)$ stable nodes.

**33.** $R_0 = 1.5$: about 58% ever infected, peak about 64. $R_0 = 0.9$: no outbreak (about 10 people total). The cycle centers on $(c/d, a/b) = (20, 10)$.

**34.** Not chaotic: it spirals into the equilibrium $(\pm4.90, \pm4.90, 9)$.

**35.** $t = \ln 2/(\alpha\pi^2) \approx 7.0$; for $n = 3$, about 0.78. Guitar: $f_1 = 214/(2\times0.65) \approx 165$ Hz.

**36.** 2000 steps instead of 500 (four times). $r = 0.5$ is (just) stable; $r = 0.7$ explodes.

**37.** Yes: speed dips to about 24.3 m/s and recovers to 25. With $K_i = 500$ it overshoots to about 26.5 m/s on the way up and rings: too much integral reduces the effective damping.

**38.** (a) 8.16 is rad/s; it's 1.30 Hz. (b) The spring sign is wrong: the force is $-kx$. (c) A temperature below the room is impossible; a sign error or wrong formula.

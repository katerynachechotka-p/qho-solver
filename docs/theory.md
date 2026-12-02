The project aims at solving Schrödinger equation for harmonic and anharmonic oscilators in an attempt to predict how the system would evolve over time. 
I am working with time-independent Schrödinger equation, which means that our energy is constant adn we are solving for some basic energy states allowed in the system. 

The  Schrödinger equation looks like the following. 

$$-\frac{\hbar^2}{2m}\frac{d^2\psi(x)}{dx^2} + V(x)\psi(x) = E\psi(x)$$

It is the same for both harmonic and anharmonic oscilators.
Major difference is contained within potential energy term:

$$-\{V(x)\psi(x)}$$

Kinetic energy term - $$-\frac{\hbar^2}{2m}\frac{d^2\psi(x)}{dx^2}$$ -  remains unchanged. 


Mathematic method applied explained and derived below. 


At its core, I use two things: Taylor series and linear algebra.

In the README.md I mention that I use the finite difference method, but let me elaborate on what constitutes it.

We use the finite difference method to approximate the value of a derivative of some unknown function when we know just some values on the grid but don't actually have a formula for the function (that would have been too easy, but the function is the thing we are trying to solve for, so naturally we don't have it).

The derivative is defined as a limit:

$$
\frac{df}{dx} = \lim_{\Delta x \to 0} \frac{f(x+\Delta x) - f(x)}{\Delta x}
$$

We can relax the condition $\Delta x \to 0$ and instead keep $\Delta x$ small but finite, so we get the following approximation:

$$
\frac{df}{dx} \approx \frac{f(x+\Delta x) - f(x)}{\Delta x}
$$

Now let's make use of Taylor series. $f(t+\Delta t)$ can be represented as the following:

$$
f(t+\Delta t) = f(t) + \Delta t\, f'(t) + \frac{\Delta t^2}{2!} f''(t) + \frac{\Delta t^3}{3!} f'''(t) + \dots
$$


Finally, as we substitute $f(t+\Delta t)$ into the approximation formula, we derive the following equation:

$$\frac{f(t+\Delta t) - f(t)}{\Delta t} = \frac{\left(f(t) + \frac{\Delta t}{1!}f'(t) + \frac{\Delta t^2}{2!}f''(t) + \frac{\Delta t^3}{3!}f'''(t) + \dots\right) - f(t)}{\Delta t}$$

The $f(t)$ term in the Taylor series and $-f(t)$ cancel each other out, and each $\Delta t$ has its power reduced by $1$ due to the division:

$$\Rightarrow f'(t) + \frac{\Delta t}{2!}f''(t) + \frac{\Delta t^2}{3!}f'''(t) + \dots$$

Here, $f'(t)$ is our exact derivative, which means every subsequent term represents truncation error. Because the leading error term scales linearly with $\Delta t$ (making this a first-order accurate method, or $\mathcal{O}(\Delta t)$), reducing the error by a factor of $100$ requires reducing $\Delta t$ by a factor of $100$ as well—which is not computationally ideal.

This is an example of a **forward difference**. There are also **backward** and **central** differences, which use $f(t) - f(t-\Delta t)$ and $f(t+\Delta t) - f(t-\Delta t)$ in the numerator, respectively.

However, the Schrödinger equation is not a first-order differential equation—it is a second-order differential equation (in space), so we need to go a step further to generalize our finite difference method for second-order differential equations.









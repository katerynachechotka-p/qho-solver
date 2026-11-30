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
\frac{df}{dt} = \lim_{\Delta t \to 0} \frac{f(t+\Delta t) - f(t)}{\Delta t}
$$

We can relax the condition $\Delta t \to 0$ and instead keep $\Delta t$ small but finite, so we get the following approximation:

$$
\frac{df}{dt} \approx \frac{f(t+\Delta t) - f(t)}{\Delta t}
$$

Now let's make use of Taylor series. $f(t+\Delta t)$ can be represented as the following:

$$
f(t+\Delta t) = f(t) + \Delta t\, f'(t) + \frac{\Delta t^2}{2!} f''(t) + \frac{\Delta t^3}{3!} f'''(t) + \dots
$$











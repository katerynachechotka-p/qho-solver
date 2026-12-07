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

The second derivative is the derivative of the first derivative. Since this project uses the **central difference** method, I write it with half steps on each side of $t$:

$$
\frac{d^2 f}{dt^2} = \lim_{\Delta t \to 0} \frac{f'(t+\tfrac{\Delta t}{2}) - f'(t-\tfrac{\Delta t}{2})}{\Delta t}
$$

It is important to stay consistent about which scheme (forward, backward or central difference) is used throughout. In this project, I use central differences everywhere.

We already know how to express first-order derivatives with finite differences. The goal is to combine Taylor expansions so that the quantity we want, $\frac{d^2 f}{dt^2}$, is isolated, and everything left over becomes the error term.

Expanding $f$ one step forward and one step backward:

$$
f(t+\Delta t) = f(t) + \Delta t\, f'(t) + \frac{\Delta t^2}{2} f''(t) + \frac{\Delta t^3}{6} f'''(t) + \frac{\Delta t^4}{24} f''''(t) + \dots
$$

$$
f(t-\Delta t) = f(t) - \Delta t\, f'(t) + \frac{\Delta t^2}{2} f''(t) - \frac{\Delta t^3}{6} f'''(t) + \frac{\Delta t^4}{24} f''''(t) - \dots
$$

Adding the two expansions cancels all odd-order terms ($f'$, $f'''$, ...):

$$
f(t+\Delta t) + f(t-\Delta t) = 2f(t) + \Delta t^2 f''(t) + \frac{\Delta t^4}{12} f''''(t) + \dots
$$

Subtracting $2f(t)$ removes the zeroth-order term, and dividing by $\Delta t^2$ isolates the second derivative. This gives the **three-point stencil**:

$$
f''(t) = \frac{f(t+\Delta t) - 2f(t) + f(t-\Delta t)}{\Delta t^2} - \frac{\Delta t^2}{12} f''''(t) + \dots
$$

The last term is the error. It scales as $\Delta t^2$, so the method is **second-order accurate**: halving the step size reduces the error by about a factor of 4.

## Why the energies are $n + \tfrac{1}{2}$

In units $\hbar = m = \omega = 1$, the Schrödinger equation is $-\tfrac12\psi'' + \tfrac12 x^2\psi = E\psi$.

Writing $\psi = h(x)\,e^{-x^2/2}$ turns it into

$$
h'' - 2x h' + (2E - 1) h = 0 .
$$

Substituting a power series $h = \sum_k a_k x^k$ gives the recursion

$$
a_{k+2} = \frac{2k + 1 - 2E}{(k+1)(k+2)}\, a_k .
$$

For large $k$, $a_{k+2}/a_k \approx 2/k$, which is the same growth as the series of $e^{x^2}$. If the series never stops, $\psi \sim e^{x^2/2}$ blows up and cannot be normalized. The only way out is for the series to terminate at some $k = n$, which requires $2n + 1 - 2E = 0$:

$$
E_n = n + \tfrac{1}{2} .
$$

The terminating polynomials are the Hermite polynomials, which is why $\psi_n = H_n(x)\,e^{-x^2/2}$ up to normalization.


## Why the grid energies sit slightly below $n + \tfrac12$

The three-point stencil applied to a plane wave $e^{ikx}$ gives

$$
\frac{e^{ik\Delta x} - 2 + e^{-ik\Delta x}}{\Delta x^2}\,e^{ikx} = -\left(k^2 - \frac{k^4 \Delta x^2}{12} + \dots\right) e^{ikx} .
$$

So the discrete kinetic energy $-\tfrac12 D_2$ is $\tfrac{k^2}{2} - \tfrac{k^4\Delta x^2}{24}$: slightly smaller than the true $\tfrac{k^2}{2}$. The grid systematically underestimates kinetic energy, so every eigenvalue comes out a little low.

For the ground state, $\langle p^4 \rangle = \tfrac34$, so the predicted shift is

$$
\Delta E_0 \approx -\frac{\Delta x^2}{24}\langle p^4 \rangle = -\frac{\Delta x^2}{32} .
$$

With $N = 300$ and $L = 8$, $\Delta x = 16/299$, which predicts an error of $8.95 \times 10^{-5}$. That matches the measured error, so the solver behaves exactly as the theory says it should. Higher states oscillate faster (larger $k$), so their errors grow with $n$.

## References

- D. J. Griffiths, *Introduction to Quantum Mechanics*, Ch. 2 (harmonic oscillator)
- S. Brunton, "Numerical Differentiation with Finite Difference Derivatives" (YouTube lecture)
- R. J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations*, Ch. 1

- 



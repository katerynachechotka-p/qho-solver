The project aims at solving Schrödinger equation for harmonic and anharmonic oscilators in an attempt to predict how the system would evolve over time. 
I am working with time-independent Schrödinger equation, which means that our energy is constant adn we are solving for some basic energy states allowed in the system. 

The  Schrödinger equation looks like the following. 

$$-\frac{\hbar^2}{2m}\frac{d^2\psi(x)}{dx^2} + V(x)\psi(x) = E\psi(x)$$

It is the same for both harmonic and anharmonic oscilators.
Major difference is contained within potential energy term:

$$-\{V(x)\psi(x)}$$

Kinetic energy term - $$-\frac{\hbar^2}{2m}\frac{d^2\psi(x)}{dx^2}$$ -  remains unchanged. 


Mathematic method applied explained and derived below. 


At its core, I use two things: Tylor Series and Linear algebra. 
In the README.md I mention that I use finite difference method but let me elaborate what constituties it. 

We use finite difference method to approximate value of a derivative of some unknown function when we know just some values on the grid but don't actually have a formula for the actual function (it would have bene too easy but function is a thing we are trying to solve for so naturally we don't have it). 

df/dt = lim delta t - > f(t+deltat) - f(t) / delta t











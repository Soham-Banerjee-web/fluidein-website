const reducedMotion = window.matchMedia(
    '(prefers-reduced-motion: reduce)'
);

const video = document.querySelector('.product-video');
const toggle = document.querySelector('.motion-toggle');

let userPaused = reducedMotion.matches;

/* Fixed background video controller */

function updateMotionButton() {
    if (!toggle || !video) return;

    toggle.textContent = video.paused
        ? 'PLAY VIDEO'
        : 'PAUSE VIDEO';

    toggle.setAttribute(
        'aria-pressed',
        String(video.paused)
    );
}

if (video) {
    video.muted = true;
    video.defaultMuted = true;
    video.playsInline = true;
    video.loop = true;
    video.preload = 'auto';

    function showVideo() {
        video.classList.add('ready');
        updateMotionButton();
    }

    video.addEventListener('loadeddata', showVideo);
    video.addEventListener('playing', showVideo);
    video.addEventListener('pause', updateMotionButton);

    video.addEventListener('error', () => {
        video.classList.remove('ready');

        if (toggle) toggle.hidden = true;

        console.warn(
            'Video unavailable:',
            video.currentSrc
        );
    });

    if (video.readyState >= 2) {
        showVideo();
    }

    if (!userPaused) {
        video.play().catch(updateMotionButton);
    }

    toggle?.addEventListener('click', () => {
        userPaused = !video.paused;

        if (userPaused) {
            video.pause();
        } else {
            video.play().catch(console.warn);
        }

        updateMotionButton();
    });

    document.addEventListener('visibilitychange', () => {
        if (document.hidden) {
            video.pause();
        } else if (!userPaused) {
            video.play().catch(() => {});
        }
    });

    reducedMotion.addEventListener('change', event => {
        if (event.matches) {
            userPaused = true;
            video.pause();
        }

        updateMotionButton();
    });

    updateMotionButton();
}

/* Homepage-style product typography */

const headline = document.querySelector('h1');

const titles = {
    'FLUIDMEC.': ['FLUID', 'MEC.'],
    'EFM ACADEMY.': ['EFM', 'ACADEMY.'],
    'FLUNAV.': ['FLU', 'NAV.'],
    'FLUSIM.': ['FLU', 'SIM.']
};

if (headline) {
    const original = headline.textContent.trim();

    if (titles[original]) {
        headline.replaceChildren();

        titles[original].forEach(text => {
            const line = document.createElement('span');

            line.className = 'hero-line';
            line.textContent = text;

            headline.appendChild(line);
        });
    }
}

function fitHeadline() {
    if (!headline || !headline.clientWidth) return;

    headline.querySelectorAll('.hero-line')
        .forEach(line => {
            line.style.fontSize = '';

            const available = headline.clientWidth;
            const required = line.getBoundingClientRect().width;

            if (required > available) {
                const size = parseFloat(
                    getComputedStyle(line).fontSize
                );

                line.style.fontSize =
                    (size * available / required * .98) + 'px';
            }
        });
}

/* Scroll-driven animation */

const elements = [
    ...document.querySelectorAll('.reveal')
];

document.documentElement.classList.add('js');

function clamp(value, min, max) {
    return Math.min(max, Math.max(min, value));
}

let scheduled = false;

function renderScroll() {
    const height = window.innerHeight;

    elements.forEach(element => {
        if (reducedMotion.matches) {
            element.style.setProperty(
                '--reveal-opacity', '1'
            );

            element.style.setProperty(
                '--reveal-y', '0px'
            );

            return;
        }

        const rect = element.getBoundingClientRect();

        const previousOffset = parseFloat(
            element.style.getPropertyValue('--reveal-y')
        ) || 0;

        const top = rect.top - previousOffset;

        const progress = clamp(
            (height * .95 - top) / (height * .4),
            0,
            1
        );

        const eased = 1 - Math.pow(1 - progress, 3);

        const offset = 100 * (1 - eased);

        element.style.setProperty(
            '--reveal-opacity',
            String(eased)
        );

        element.style.setProperty(
            '--reveal-y',
            offset + 'px'
        );
    });

    scheduled = false;
}

function requestRender() {
    if (!scheduled) {
        scheduled = true;
        requestAnimationFrame(renderScroll);
    }
}

window.addEventListener(
    'scroll',
    requestRender,
    { passive: true }
);

window.addEventListener('resize', () => {
    fitHeadline();
    requestRender();
});

reducedMotion.addEventListener(
    'change',
    requestRender
);

/* Close product navigation dropdown */

document.addEventListener('click', event => {
    document.querySelectorAll('.product-menu[open]')
        .forEach(menu => {
            if (!menu.contains(event.target)) {
                menu.removeAttribute('open');
            }
        });
});

document.addEventListener('keydown', event => {
    if (event.key === 'Escape') {
        document.querySelectorAll('.product-menu[open]')
            .forEach(menu => {
                menu.removeAttribute('open');
            });
    }
});

fitHeadline();
renderScroll();

if (document.fonts) {
    document.fonts.ready.then(fitHeadline);
}

console.log('Fluidein cinematic product page ready.');

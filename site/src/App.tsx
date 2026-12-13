import { NavLink, Route, Routes } from "react-router-dom";
import Home from "./pages/Home";
import Practice from "./pages/Practice";
import HowToUse from "./pages/HowToUse";

const links = [
  { to: "/", label: "Home", end: true },
  { to: "/practice", label: "Practice Synthesis" },
  { to: "/how-to-use", label: "How To Use" },
];

export default function App() {
  return (
    <div className="layout">
      <header><h1>Synthetic</h1><p className="hint">by dylan mach</p></header>
      <nav aria-label="Main">
        {links.map((l) => <NavLink key={l.to} to={l.to} end={l.end}>{l.label}</NavLink>)}
      </nav>
      <main>
        <Routes>
          <Route path="/" element={<Home />} />
          <Route path="/practice" element={<Practice />} />
          <Route path="/how-to-use" element={<HowToUse />} />
          <Route path="*" element={<p>Page not found.</p>} />
        </Routes>
      </main>
    </div>
  );
}

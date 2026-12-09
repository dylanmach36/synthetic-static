import React from "react";
import ReactDOM from "react-dom/client";
import { HashRouter } from "react-router-dom";
import "@fontsource-variable/nunito-sans";
import App from "./App";
import "./styles.css";

// HashRouter keeps page links working on GitHub Pages (URLs look like .../#/practice).
ReactDOM.createRoot(document.getElementById("root")!).render(
  <React.StrictMode>
    <HashRouter>
      <App />
    </HashRouter>
  </React.StrictMode>
);

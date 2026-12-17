import Stats from "../components/Stats";

export default function Home() {
  return (
    <>
      <h2>A tool to practice organic chemistry synthesis problems</h2>
      <p>
        Welcome to Synthetic! Synthetic's goal is to help you gain confidence in synthesis problems by
        providing over 500,000 possible problems for you to practice. Practicing takes a single click of
        a button, and answers are provided for each problem. Synthetic is a free tool and will always be free.
      </p>
      <p>
        If you want to provide feedback or report any bugs / negative experiences you've faced while using
        this website, you can post an issue on the GitHub.
      </p>
      <p>
        The reactions are computed with RDKit. Thank you to RDKit for making this website possible.
      </p>
      <p>
        Created by: Dylan Mach
      </p>
      <Stats />
      <p><a href="https://github.com/dylanmach36/synthetic-static">GitHub link</a></p>
    </>
  );
}
